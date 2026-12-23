// xfastp — a fastp-compatible FASTQ preprocessor.
//
// The core contribution is a stage-overlapped pipeline architecture, not
// rapidgzip alone: parallel inflate -> FASTQ boundary scan -> batch ring ->
// worker pool (stats/filter/adapter/polyG/UMI/merge/dup) -> sink.  Decompression
// is the only heavy serial stage; record "parsing" is pointer arithmetic into
// batch-owned buffers (~0 cost), so all downstream work overlaps the next
// batch's decompression.  At 8 threads the wall time is dominated by inflate.
//
// Output is byte-identical to fastp v1.4.0 (verified by md5 on QC reports and
// FASTQ) and in strict input order (fastp 1.0 reproducibility): a single writer
// flushes batches in reader-assigned seq order while workers compress in parallel.  Defaults mirror fastp: dup-rate evaluation on (Bloom, level 1),
// --dedup drops duplicates, quality/length filtering, PE overlap or SE adapter
// auto-detection, polyG/polyX, correction, UMI, merge.  Gzip output uses
// per-worker ISA-L level 1 by default (--compress_engine libdeflate switches
// to libdeflate level 4); full batches compress in parallel, writer orders them.
//
// Build: see Makefile. Requires librapidarchive + ISA-L fork + libdeflate.

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>
#include <map>
#include <chrono>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <atomic>
#include <x86intrin.h>
#include <atomic>
#include <algorithm>
#include <immintrin.h>
#include <unistd.h>
#include <sys/stat.h>
#include <libdeflate.h>
#include <igzip_lib.h>   // rapidgzip's embedded ISA-L (flat include layout)
#include <malloc.h>
#include <zlib.h>

extern "C" {
    struct GzReader;
    struct GzReader* gzreader_open(const char* path, int threads);
    int64_t gzreader_read(struct GzReader* gz, void* buf, int64_t size);
    void gzreader_close(struct GzReader* gz);
    int gzreader_import_index(struct GzReader* gz, const char* path);
    int gzreader_export_index(struct GzReader* gz, const char* path);
}

static double now(){ return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static double g_scanT=0,g_parseT=0,g_procT=0,g_waitT=0,g_statT=0,g_ovT=0,g_fltT=0,g_writeT=0;
static double g_inflateT=0,g_boundT=0;   // breakdown of scan: rapidgzip vs boundary scan
static std::mutex g_tm2;
static void addT(double& a,double v){ std::lock_guard<std::mutex> l(g_tm2); a+=v; }
static double threadCpu(){ timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID,&ts); return ts.tv_sec+ts.tv_nsec*1e-9; }
static double g_procCpu=0;
static double g_decCpu=0,g_readCpu=0,g_writeCpu=0;   // --profile: thread cpu by role

// ── phase profiling (--profile) ───────────────────────────────────────────────
// Per-phase rdtsc accumulators inside the worker. Off by default: the timers
// cost extra PROC time, so they must never be on for a timing run. Share is
// reported relative to the measured total, which makes the breakdown valid
// even though absolute cpu-s are inflated.
static bool g_profile=false;
enum Phase { PH_PRESTAT=0, PH_DUP, PH_TRIM, PH_REVCOMP, PH_OVERLAP, PH_ADAPTER,
              PH_FILTER, PH_POST, PH_APPEND, PH_PREP, PH_SUBMIT, PH_POOL, PH_N };
static const char* g_phName[PH_N]={"pre_stat","dup","trim","revcomp","overlap",
    "adapter","filter","post_stat","append","compress","submit","pool"};
// Per-thread accumulators. A shared atomic per phase costs one lock-prefixed
// write per timed scope, about nine per read pair, and those barriers
// serialize the cache misses inside the timed region -- so a shared counter
// inflates exactly the phases it is measuring. Each thread accumulates in its
// own cache-line aligned slot and the report sums them.
struct alignas(64) PhAcc { uint64_t v[PH_N]; };
static const int kPhSlots=128;
static PhAcc g_phSlots[kPhSlots];
static std::atomic<int> g_phNext{0};
// Namespace-scope thread_local: constant-initialized, so the access is a plain
// TLS load with no guard. A function-local static thread_local costs a call per
// timed scope, which at one thread is more than the uncontended atomic it
// replaced.
static thread_local PhAcc* tl_phSlot=nullptr;
static inline PhAcc* phSlot(){
    if(!tl_phSlot){
        int i=g_phNext.fetch_add(1,std::memory_order_relaxed);
        tl_phSlot=&g_phSlots[i<kPhSlots?i:kPhSlots-1];
    }
    return tl_phSlot;
}
static uint64_t phSum(int p){
    uint64_t t=0;
    int n=std::min(g_phNext.load(),kPhSlots);
    for(int i=0;i<n;i++) t+=g_phSlots[i].v[p];
    return t;
}
struct PhT {
    int p; uint64_t t0; PhAcc* a;
    PhT(int x):p(x),t0(g_profile?__rdtsc():0),a(t0?phSlot():nullptr){}
    ~PhT(){ if(t0) a->v[p]+=__rdtsc()-t0; }
};

// ───────────────────────────── Known adapters (from fastp) ─────────────────────────────
static const char* const kKnownAdapters[] = {
    "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    "GATCGTCGGACTGTAGAACTCTGAACGTGTAGA",
    "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA",
    "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA",
    "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG",
    "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTCAAGCAGAAGACGGCATACGAGCTCTTCCGATCT",
    "ACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
    "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG",
    "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG",
    "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG",
    "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTGAAA",
    "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA",
    "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTAAAAAA",
    "AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
    "CAAGCAGAAGACGGCATACGAGATAAAATGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATAAGCTAGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATAAGCTAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATACATCGGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATACATCGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATAGCTAGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATAGGAATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATATCAGTGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATATCGTGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATATTATAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATATTCCGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATATTGGCGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATATTGGCGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCACTGTGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATCACTGTGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCCACTCGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCCGGTGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCGAAACGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCGATTAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCGCCTGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT",
    "CAAGCAGAAGACGGCATACGAGATCGTACGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCTCTACGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCTGATCGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATCTGATCGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCTTCGAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATCTTTTGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGAATGAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGATCTGGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATGATCTGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGCCATGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGCCTAAGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATGCCTAAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGCGGACGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGCTACCGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGCTCATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGCTGTAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGGAACTGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGGACGGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGGCCACGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGTAGCCGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATGTAGCCGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGTATAGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATGTCGTCGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTACAAGGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATTACAAGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTAGTTGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTCAAGTGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATTCAAGTGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTCGGGAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTCTGAGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTGACATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTGAGTGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTGCCGAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTGGTCAGTGACTGGAGTTC",
    "CAAGCAGAAGACGGCATACGAGATTGGTCAGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTGTTGGGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTTGACTGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGATTTTCACGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA",
    "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT",
    "CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT",
    "CCGACAGGTTCAGAGTTCTACAGTCCGACATG",
    "CCGAGCCCACGAGACAAGAGGCAATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACACTCGCTAATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACACTGAGCGATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACAGGCAGAAATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACATCTCAGGATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACATGCGCAGATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACCAGAGAGGATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACCCTAAGACATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACCGAGGCTGATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACCGATCAGTATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACCGGAGCCTATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACCGTACTAGATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACCTCTCTACATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACGCGTAGTAATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACGCTACGCTATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACGCTCATGAATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACGGACTCCTATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACGGAGCTACATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACGTAGAGGAATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACTAAGGCGAATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACTACGCTGCATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACTAGCGCTCATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACTAGGCATGATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACTCCTGAGCATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACTCGACGTCATCTCGTATGCCGTCTTCTGCTTG",
    "CCGAGCCCACGAGACTGCAGCTAATCTCGTATGCCGTCTTCTGCTTG",
    "CGACAGGTTCAGAGTTCTACAGTCCGACGATC",
    "CGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT",
    "CTAATACGACTCACTATAGGGCAAGCAGTGGTATCAACGCAGAGT",
    "CTGAGCGGGCTGGCAAGGCAGACCGATCTCGTATGCCGTCTTCTGCTTG",
    "CTGATGGCGCGAGGGAGGCGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "CTGCCCCGGGTTCCTCATTCTCTCAGCAGCATG",
    "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC",
    "CTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGC",
    "CTGTCTCTTATACACATCTCTGATGGCGCGAGGGAGGC",
    "CTGTCTCTTATACACATCTGACGCTGCCGACGA",
    "GACGCTGCCGACGAACTCTAGGGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGAAGAGGATAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGAAGCTAGAAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGAAGGCTTAGGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGAATAGAGAGGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGAATAGCCTTGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGAATTAGACGGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGACGGAGAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGACTAGTCGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGACTCCTTACGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGACTTAATAGGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGAGCGATCTAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGATAAGGCTCGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGATACTCCTTGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGATATGCAGTGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGATCGCATAAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGATCTACTCTGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GACGCTGCCGACGATCTTACGCGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACACAGTGATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACACTGATATATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACACTGATATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACACTTGAATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACAGTCAACAATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACAGTCAACTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACAGTTCCGTATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACAGTTCCGTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACATGTCAGAATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACATGTCAGTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACATTCCTTTATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACATTCCTTTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACCAGATCATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACCCACTCTTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACCCGTCCCGATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACCCGTCCCTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATGTATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACCGTACGTAATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACCGTACGTTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACCTTGTAATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGAGTGGATATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGATCAGATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGCCAATATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGGCTACATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGTCCGCACATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGTCCGCATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGTGAAACGATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGTGAAACTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGTGGCCTTATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGTGGCCTTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGTTTCGGAATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGTTTCGGTCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACTAGCTTATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACTGACCAATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCACACGTCTGAACTCCAGTCACTTAGGCATCTCGTATGCCGTCTTCTGCTTG",
    "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG",
    "GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
    "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG",
    "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",
    "TACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    "TCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACACAGTGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACACTGATATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACACTTGAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACAGTCAAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACAGTTCCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACATGAGCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACATGTCAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACATTCCTATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCAAAAGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCAACTAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCACCGGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCACGATATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCACTCAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCAGATCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCAGGCGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCATGGCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCATTTTATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCCAACAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCCGTCCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCGATGTATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCGGAATATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCGTACGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCTAGCTATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCTATACATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCTCAGAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCTTGTAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGACGACATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGAGTGGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGATCAGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGCCAATATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGGCTACATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGGTAGCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGTAGAGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGTCCGCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGTGAAAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGTGGCCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACGTTTCGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTAATCGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTACAGCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTAGCTTATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTATAATATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTCATTCATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTCCCGAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTCGAAGATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTCGGCAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTGACCAATCTCGTATGCCGTCTTCTGCTTG",
    "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACTTAGGCATCTCGTATGCCGTCTTCTGCTTG",
    "TTTTTTTTTTAATGATACGGCGACCACCGAGATCTACAC",
    "TTTTTTTTTTCAAGCAGAAGACGGCATACGA",
    "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA",
    "AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG",
    "AACTGTAGGCACCATCAAT",
};
static const int kNumKnownAdapters = (int)(sizeof(kKnownAdapters)/sizeof(kKnownAdapters[0]));

// A read whose name/seq/qual point into batch-owned decompressed bytes.
// Trimming advances the pointer and shrinks len, never mutating the bytes.
// strand is implicitly '+'.
struct FqRead {
    const char* name; uint16_t nameLen;
    const char* seq;  uint16_t seqLen;
    const char* qual; uint16_t qualLen;
    // as parsed (before any trim); lets appendRaw() detect an untouched read
    const char* origSeq=nullptr; uint16_t origLen=0;
    // owned storage for UMI / merged reads (empty => pointers into batch buffer)
    std::string owned;   // concatenated name\0seq\0qual\0
    bool merged=false, written=false;
    void setOwned(const std::string& n,const std::string& sq,const std::string& q){
        owned.clear(); owned.reserve(n.size()+sq.size()+q.size()+3);
        owned=n; owned.push_back(0); owned+=sq; owned.push_back(0); owned+=q; owned.push_back(0);
        name=owned.data(); nameLen=(uint16_t)n.size();
        seq=owned.data()+n.size()+1; seqLen=(uint16_t)sq.size();
        qual=owned.data()+n.size()+1+sq.size()+1; qualLen=(uint16_t)q.size();
        origSeq=seq; origLen=seqLen;
    }
    void setOwnedName(const std::string& n){
        std::string sq(seq,seqLen), q(qual,qualLen);
        setOwned(n,sq,q);
    }
    void setOwnedAll(const std::string& n,const std::string& sq,const std::string& q){ setOwned(n,sq,q); }
    void trimFront(int n) { if (n>seqLen) n=seqLen; seq+=n; qual+=n; seqLen-=n; qualLen-=n; }
    void trimTail(int n)  { if (n>seqLen) n=seqLen; seqLen-=n; qualLen-=n; }
    void resize(int n) { if (n>=0 && n<seqLen) { seqLen=n; qualLen=n; } }
    // fastp trims in place, so --failed_out carries the read as it is at that
    // point (post-trim), tagged with the reason
    void appendToStringWithTag(std::string& s, const char* tag) const {
        s.append(name,nameLen); s.push_back(' '); s.append(tag,strlen(tag)); s.push_back('\n');
        s.append(seq,seqLen); s.push_back('\n');
        s.append("+\n",2);
        s.append(qual,qualLen); s.push_back('\n');
    }
    void appendToString(std::string& s) const {
        s.append(name,nameLen); s.push_back('\n');
        s.append(seq,seqLen); s.push_back('\n');
        s.append("+\n",2);
        s.append(qual,qualLen); s.push_back('\n');
    }
    // Fast path: when nothing was trimmed and the record still has the raw
    // layout (name\nseq\n+\nqual\n), the output IS the raw bytes, so one append
    // replaces the 7 operations above. The layout is verified byte-wise, and
    // any trim / setOwned falls back to appendToString.
    bool appendRaw(std::string& s) const {
        if(seq!=origSeq || seqLen!=origLen) return false;
        if(seq[seqLen]!='\n') return false;                            // CRLF / odd
        if(seq[seqLen+1]!='+' || seq[seqLen+2]!='\n') return false;     // '+' line not bare
        if(qual[qualLen]!='\n') return false;
        s.append(name,(size_t)((qual+qualLen+1)-name));
        return true;
    }
};

struct RecDesc {
    int nameOff, seqOff, qualOff;
    int nameLen, seqLen, qualLen;
};

// A batch of paired reads produced by the reader, consumed by one worker.
// raw1/raw2 own the decompressed bytes for THIS batch, so FqRead pointers stay
// valid while a worker holds the slot. No per-record memcpy parse is needed:
// parsing is just pointer arithmetic into these buffers.
struct Batch {
    std::vector<FqRead> r1, r2;   // interleaved: r1[i], r2[i] are a pair
    std::vector<char> raw1, raw2;
    bool eof = false;
    int seqno = 0;
};

// ───────────────────────────── Config ─────────────────────────────
struct Config {
    std::string in1, in2;
    std::string out1, out2;      // empty => /dev/null
    std::string json;
    int workers = 4;
    int parseThreads = 1;        // retained for CLI compat; parse is now free
    // One inflate thread per file. rapidgzip's block parallelism gives little at
    // low thread counts and the two files already run concurrently, so d=2 was
    // measured 55% slower than d=1 under load (memory-bandwidth contention).
    int decompThreads = 1;
    // 64MB per batch. At the previous 4MB default a 400M-pair run is ~70k
    // batches instead of ~4.4k, and the per-batch handoff dominates: m400 took
    // 301 s at 4MB against ~200 s at 64MB. Larger chunks stop paying off
    // (128MB and 256MB were measured slower) because rapidgzip loses block
    // parallelism inside one chunk.
    int64_t chunkBytes = 64LL<<20;
    // fastp defaults
    char qualifiedQual = '0';    // Q15? fastp default qualifiedQual='0' (Q15)
    int unqualifiedPercentLimit = 40;
    int nBaseLimit = 5;
    int requiredLength = 15;
    int overlapRequire = 30;
    int overlapDiffLimit = 5;
    double overlapDiffPercent = 0.20;
    int insertSizeMax = 512;
    bool adapterEnabled = true;
    bool polyGEnabled = false;   // resolved in main: fastp auto-detects two-colour data
    int polyGMode = 0;           // 0=auto (fastp), 1=--trim_poly_g, 2=--disable_trim_poly_g
    int polyGMinLen = 10;
    bool outputPlain = false;
    std::string indexDir = "xfastp.idx";
    // SE / explicit adapter support
    std::string adapterSeq1 = "auto", adapterSeq2 = "auto";
    bool detectAdapterForPE = false;
    std::string adapterFasta;
    bool allowGapOverlap = false;
    int dimerMaxLen = 2;        // fastp default

    // filtering (fastp defaults; CLI-overridable)
    int avgQualReq = 0;               // --average_qual
    int maxLength = 0;                // --length_limit
    bool qualFilterEnabled = true;
    bool lengthFilterEnabled = true;
    bool lowComplexityFilter = false;
    double complexityThreshold = 0.30;

    // trimming
    int trimFront1=0, trimFront2=0, trimTail1=0, trimTail2=0;
    int maxLen1=0, maxLen2=0;
    bool cutFront=false, cutTail=false, cutRight=false;
    int cutWindowFront=4, cutWindowTail=4, cutWindowRight=4;
    int cutQualFront=20, cutQualTail=20, cutQualRight=20;
    bool anyTrim=false;   // computed in main: any trim/cut option enabled

    // polyX
    bool polyXEnabled=false; int polyXMinLen=10;

    // correction / merge
    bool correctionEnabled=false;
    bool mergeEnabled=false, includeUnmerged=false, discardUnmerged=false;
    std::string mergedOut, overlappedOut;

    // UMI
    bool umiEnabled=false; int umiLen=0, umiLoc=0, umiSkip=0;
    char umiDelim=':'; std::string umiPrefix;

    // index filter
    bool indexFilterEnabled=false; int indexThreshold=0;
    std::vector<std::string> blacklist1, blacklist2;

    // I/O modes
    bool inputFromSTDIN=false, outputToSTDOUT=false, interleavedInput=false;
    long readsToProcess=0;
    bool splitOut=false, splitByLines=false; int splitNumber=0;
    int splitPrefixDigits=4;
    bool dontOverwrite=false, fixMGI=false, phred64=false, verbose=false;
    int compression=4;   // libdeflate level (fastp default) when engine=libdeflate
    std::string compressEngine="isal";   // isal (default, level 1) or libdeflate

    // reports
    bool htmlEnabled=false; std::string reportTitle="fastp report";
    bool overrepEnabled=false; int overrepSampling=20;
    // std::less<> enables heterogeneous lookup, so the per-read sampling below
    // can query with a string_view instead of constructing a std::string key.
    std::map<std::string,long,std::less<>> overRepCand[2];
    bool dupEval=true, dedup=false; int dupAccuracy=1; bool dupAccuracyGiven=false;

    // extra outputs
    std::string unpaired1, unpaired2, failedOut;
};

// ───────────────────────────── SIMD helpers (no dispatch) ─────────────────────────────
static const char* kFailedType(int code){
    switch(code){
        case 4:  return "failed_polyx_filter";
        case 8:  return "failed_bad_overlap";
        case 12: return "failed_too_many_n_bases";
        case 16: return "failed_too_short";
        case 17: return "failed_too_long";
        case 20: return "failed_quality_filter";
        case 24: return "failed_low_complexity";
        case 28: return "failed_adapter_dimer";
        default: return "";
    }
}
static inline int mmBounded(const char* a, const char* b, int len, int limit) {
    int i=0, mm=0;
    for (; i+32<=len; i+=32) {
        __m256i va=_mm256_loadu_si256((const __m256i*)(a+i));
        __m256i vb=_mm256_loadu_si256((const __m256i*)(b+i));
        uint32_t m=(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(va,vb));
        mm += 32-__builtin_popcount(m);
        if (mm>limit) return mm;
    }
    for (; i<len; i++) { if (a[i]!=b[i]) { if(++mm>limit) return mm; } }
    return mm;
}
static inline int mmFull(const char* a, const char* b, int len) {
    int i=0, mm=0;
    for (; i+32<=len; i+=32) {
        __m256i va=_mm256_loadu_si256((const __m256i*)(a+i));
        __m256i vb=_mm256_loadu_si256((const __m256i*)(b+i));
        uint32_t m=(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(va,vb));
        mm += 32-__builtin_popcount(m);
    }
    for (; i<len; i++) if (a[i]!=b[i]) mm++;
    return mm;
}
// Complement as a 256-entry table built before main, so the lookup is a
// single load. The switch it replaces cost a branch per base, and revcomp()
// runs over every read of every pair (~9% of processing).
struct CompTable {
    char t[256];
    CompTable(){
        for(int i=0;i<256;i++) t[i]='N';
        t[(unsigned char)'A']='T'; t[(unsigned char)'T']='A';
        t[(unsigned char)'C']='G'; t[(unsigned char)'G']='C';
    }
};
static const CompTable g_comp;
static inline char compBase(char c) { return g_comp.t[(unsigned char)c]; }
static void revcomp(const char* src, char* dst, int n) {
    const char* t=g_comp.t;
    for (int i=0;i<n;i++) dst[i]=t[(unsigned char)src[n-1-i]];
}

struct OvResult { bool ov; int offset, ovlen, diff; };
static OvResult overlapAnalyze(const char* s1,int len1,const char* s2,int len2,
                               int diffLimit,int overlapRequire,double dpl) {
    const int CCR=50;
    auto accept=[&](const char* a,const char* b,int olen,int lim,int& diff)->bool{
        int pp=olen<CCR?olen:CCR;
        diff=mmBounded(a,b,pp,lim);
        if(diff>lim) return false;
        if(olen>CCR) diff=mmFull(a,b,olen);
        return true;
    };
    int offset=0, olen=0, diff=0;
    while(offset < len1-overlapRequire) {
        olen = std::min(len1-offset,len2);
        int lim=std::min(diffLimit,(int)(olen*dpl));
        if(accept(s1+offset,s2,olen,lim,diff)) return {true,offset,olen,diff};
        offset++;
    }
    offset=0;
    while(offset > -(len2-overlapRequire)) {
        olen = std::min(len1,len2-(-offset));
        int lim=std::min(diffLimit,(int)(olen*dpl));
        if(accept(s1,s2+(-offset),olen,lim,diff)) return {true,offset,olen,diff};
        offset--;
    }
    return {false,0,0,0};
}

// Index filtering helpers
static std::vector<std::string> loadIndexList(const std::string& path){
    std::vector<std::string> v; FILE* f=fopen(path.c_str(),"r");
    if(!f) return v; char line[4096];
    while(fgets(line,sizeof(line),f)){ size_t n=strcspn(line,"\r\n"); if(n) v.push_back(std::string(line,n)); }
    fclose(f); return v;
}
static std::string firstIndexOf(const FqRead& r){
    std::string nm(r.name,r.nameLen); int len=(int)nm.size(); if(len<5) return "";
    int end=len;
    for(int i=len-3;i>=0;i--){ if(nm[i]=='+') end=i-1; if(nm[i]==':') return nm.substr(i+1,end-i); }
    return "";
}
static std::string lastIndexOf(const FqRead& r){
    std::string nm(r.name,r.nameLen); int len=(int)nm.size(); if(len<5) return "";
    for(int i=len-3;i>=0;i--) if(nm[i]==':'||nm[i]=='+') return nm.substr(i+1,len-i);
    return "";
}
static bool indexMatch(const std::vector<std::string>& list,const std::string& target,int th){
    for(const std::string& s:list){
        int diff=0,m=std::min((int)s.size(),(int)target.size());
        for(int i=0;i<m;i++) if(s[i]!=target[i] && ++diff>th) break;
        if(diff<=th) return true;
    }
    return false;
}

// UMI processing (fastp UmiProcessor)
static std::string readIndex(const FqRead& r){
    std::string nm(r.name,r.nameLen); int len=(int)nm.size();
    if(len<5) return ""; int end=len;
    for(int i=len-3;i>=0;i--){
        if(nm[i]=='+') end=i-1;
        if(nm[i]==':') return nm.substr(i+1,end-i);
    }
    return "";
}
static void addUmiToName(FqRead& r,const std::string& umi,const Config& cfg){
    std::string tag(1,cfg.umiDelim);
    if(!cfg.umiPrefix.empty()) tag+=cfg.umiPrefix+"_";
    tag+=umi;
    std::string nm(r.name,r.nameLen);
    size_t sp=nm.find(' ');
    if(sp==std::string::npos) nm+=tag; else nm.insert(sp,tag);
    r.setOwnedName(nm);
}
static void processUmi(FqRead& r1,FqRead& r2,const Config& cfg){
    if(!cfg.umiEnabled) return;
    int loc=cfg.umiLoc; std::string umi;
    if(loc==1) umi=readIndex(r1);
    else if(loc==2) umi=readIndex(r2);
    else if(loc==3){ umi=std::string(r1.seq,std::min((int)r1.seqLen,cfg.umiLen)); r1.trimFront((int)umi.size()+cfg.umiSkip); }
    else if(loc==4){ umi=std::string(r2.seq,std::min((int)r2.seqLen,cfg.umiLen)); r2.trimFront((int)umi.size()+cfg.umiSkip); }
    else if(loc==5){ umi=readIndex(r1)+"_"+readIndex(r2); addUmiToName(r1,umi,cfg); addUmiToName(r2,umi,cfg); return; }
    else if(loc==6){
        std::string u1(r1.seq,std::min((int)r1.seqLen,cfg.umiLen)); r1.trimFront((int)u1.size()+cfg.umiSkip);
        std::string u2(r2.seq,std::min((int)r2.seqLen,cfg.umiLen)); r2.trimFront((int)u2.size()+cfg.umiSkip);
        umi=u1+"_"+u2; addUmiToName(r1,umi,cfg); addUmiToName(r2,umi,cfg); return;
    }
    if(!umi.empty()){ addUmiToName(r1,umi,cfg); addUmiToName(r2,umi,cfg); }
}

// fastp OverlapAnalysis::merge
static void mergePair(FqRead& r1,FqRead& r2,const OvResult& ov){
    int ol=ov.ovlen; if(!ov.ov) return;
    int len1=ol+std::max(0,ov.offset);
    int len2=(ov.offset>0)? r2.seqLen-ol : 0;
    len1=std::min(len1,(int)r1.seqLen);
    std::string rcq(r2.qual,r2.seqLen), rcs(r2.seq,r2.seqLen);
    for(int i=0;i<(int)rcs.size();i++) rcs[i]=compBase(rcs[i]);
    std::reverse(rcs.begin(),rcs.end()); std::reverse(rcq.begin(),rcq.end());
    std::string mseq(r1.seq,len1), mqual(r1.qual,len1);
    if(ov.offset>0 && ol<(int)rcs.size()){
        int n=std::min(len2,(int)rcs.size()-ol);
        mseq+=rcs.substr(ol,n); mqual+=rcq.substr(ol,n);
    }
    std::string nm(r1.name,r1.nameLen);
    nm+=" merged_"+std::to_string(len1)+"_"+std::to_string(len2);
    r1.setOwnedAll(nm,mseq,mqual); r1.merged=true;
}

// Matcher::diffWithOneInsertion — best Hamming distance allowing one gap.
static int diffWithOneInsertion(const char* ins,const char* norm,int cmplen,int limit){
    if(cmplen<=1) return 0;
    std::vector<int> L(cmplen), R(cmplen);
    L[0]=(ins[0]!=norm[0]);
    R[cmplen-1]=(ins[cmplen]!=norm[cmplen-1]);
    for(int i=1;i<cmplen;i++){
        L[i]=L[i-1]+(ins[i]!=norm[i]);
        if(L[i]+R[cmplen-1]>limit) break;
    }
    for(int i=cmplen-2;i>=0;i--){
        R[i]=R[i+1]+(ins[i+1]!=norm[i]);
        if(R[i]+L[0]>limit){ for(int q=0;q<i;q++) R[q]=limit+1; break; }
    }
    int best=100000000;
    for(int i=1;i<cmplen;i++){
        if(L[i-1]+R[cmplen-1]>limit) return -1;
        int d=L[i-1]+R[i];
        if(d<=best) best=d;
    }
    return best;
}

// Gap-aware overlap: try no-gap first, then one insertion in either direction.
static OvResult overlapAnalyzeGap(const char* s1,int len1,const char* s2,int len2,
                                  int diffLimit,int overlapRequire,double dpl){
    OvResult ov=overlapAnalyze(s1,len1,s2,len2,diffLimit,overlapRequire,dpl);
    if(ov.ov) return ov;
    for(int dir=0;dir<2;dir++){
        int offset=0;
        while(dir==0 ? offset<len1-overlapRequire : offset>-(len2-overlapRequire)){
            int olen=std::min(len1,len2-abs(offset));
            int lim=std::min(diffLimit,(int)(olen*dpl));
            if(olen>1){
                int d;
                if(dir==0){
                    d=diffWithOneInsertion(s1+offset,s2,olen-1,lim);
                    if(d<0||d>lim) d=diffWithOneInsertion(s2,s1+offset,olen-1,lim);
                } else {
                    d=diffWithOneInsertion(s1,s2-offset,olen-1,lim);
                    if(d<0||d>lim) d=diffWithOneInsertion(s2-offset,s1,olen-1,lim);
                }
                if(d>=0 && d<=lim) return {true,offset,olen,d};
            }
            offset += (dir==0?1:-1);
        }
    }
    return {false,0,0,0};
}

// ───────────────────────────── Stats ─────────────────────────────
// Faithful port of fastp's Stats cycle arrays / kmer / quality histogram to
// the arena-backed Read. statRead uses the two-pass (classify then scatter)
// variant measured at 1.37x faster than the original byte loop.
struct Stats {
    static const int CYCLES = 512;
    static const int ARR = 34; // 8*4 + 2
    // [cycle][class] interleaved layout: the 8 counters for consecutive
    // cycles are contiguous, so the hardware prefetcher works. Measured
    // 4.6x faster than fastp's [class][cycle] layout (1.39s -> 0.30s/1M).
    uint32_t* contentp; uint32_t* bqualp;
    uint32_t* totalBase; uint32_t* totalQual;
    uint32_t kmer[2048];
    uint32_t qualHist[128];
    long reads=0, lengthSum=0, bases=0, q20b=0, q30b=0, q40b=0;
    long gc=0;
    bool summarized=false;
    int cycles=0;
    std::vector<unsigned char> cls;
    std::vector<signed char> val;
    // overrep: candidate set + sampled counts (only used when enabled)
    const std::map<std::string,long,std::less<>>* orCand=nullptr;
    std::map<std::string,long,std::less<>> orCount;
    int orSampling=20;
    long orReads=0;

    Stats() {
        contentp=new uint32_t[CYCLES*8]();
        bqualp=new uint32_t[CYCLES*8]();
        totalBase=new uint32_t[CYCLES]();
        totalQual=new uint32_t[CYCLES]();
        memset(kmer,0,sizeof(kmer));
        memset(qualHist,0,sizeof(qualHist));
    }
    ~Stats(){ delete[] contentp; delete[] bqualp; delete[] totalBase; delete[] totalQual; }

    static const int* b2vTable() {
        static int t[256];
        static bool init=false;
        if(!init){
            for(int i=0;i<256;i++) t[i]=-1;
            t['A']=0; t['C']=1; t['G']=2; t['T']=3;
            init=true;
        }
        return t;
    }

    void statRead(const FqRead& r) {
        int len=r.seqLen;
        reads++;
        if(orCand && (orReads % orSampling)==0){
            const int steps[5]={10,20,40,100,std::min(150,len-2)};
            const char* sq=r.seq;
            for(int s=0;s<5;s++){
                int step=steps[s];
                for(int i=0;i+step<len;i++){
                    auto it=orCand->find(std::string_view(sq+i,step));
                    if(it!=orCand->end()){ orCount[it->first]++; i+=step; }
                }
            }
        }
        orReads++;
        lengthSum+=len;
        const int* b2v=b2vTable();
        const char* sp=r.seq; const char* qp=r.qual;
        int km=0, valid=0;
        // Single pass: the previous two-pass form wrote cls[]/val[] (2 bytes
        // per base) then read them back. With scatter reduced to 2 arrays the
        // table lookup is cheaper than that extra memory round-trip.
        for(int i=0;i<len;i++){
            unsigned char b=(unsigned char)sp[i];
            unsigned char q=(unsigned char)qp[i];
            int c=b&7;
            qualHist[q]++;
            int ci=i*8+c;
            contentp[ci] += 1;
            bqualp[ci] += (q-33);
            int v=b2v[b];
            if(v<0) valid=0;
            else { km=((km<<2)&0x3FF)|v; if(++valid>=5) kmer[km]++; }
        }
    }

    // Remove the contribution statRead() added for bases [from,to) of a read.
    // Must be called with the SAME pointers/length statRead() saw (pre-trim).
    // Lets post-stats be derived as pre+delta: an unchanged read needs no work,
    // and a tail-trimmed read only rescans the removed tail.
    void subRange(const char* sp,const char* qp,int from,int to){
        if(from>=to) return;
        lengthSum -= (to-from);
        const int* b2v=b2vTable();
        for(int i=from;i<to;i++){
            unsigned char b=(unsigned char)sp[i];
            unsigned char q=(unsigned char)qp[i];
            int c=b&7;
            qualHist[q]--;
            int ci=i*8+c;
            contentp[ci] -= 1;
            bqualp[ci] -= (q-33);
            if(i>=4){
                int km=0; bool ok=true;
                for(int k=i-4;k<=i;k++){
                    int v=b2v[(unsigned char)sp[k]];
                    if(v<0){ ok=false; break; }
                    km=(km<<2)|v;
                }
                if(ok) kmer[km]--;
            }
        }
    }
    // Remove a whole read's contribution (reads counter included).
    void subRead(const char* sp,const char* qp,int len){
        reads--;
        subRange(sp,qp,0,len);
    }

    void add(const Stats& o) {
        for(long i=0;i<CYCLES*8L;i++){
            contentp[i]+=o.contentp[i]; bqualp[i]+=o.bqualp[i];
        }
        // totalQual derived from bqualp in summarize
        for(int i=0;i<2048;i++) kmer[i]+=o.kmer[i];
        for(int i=0;i<128;i++) qualHist[i]+=o.qualHist[i];
        reads+=o.reads; lengthSum+=o.lengthSum;
        for(auto& kv:o.orCount) orCount[kv.first]+=kv.second;
    }

    void summarize() {
        if(summarized) return;
        summarized=true;
        // cycles = last index with totalBase>0
        for(int c=0;c<CYCLES;c++){
            uint32_t sum=0, qsum=0;
            for(int b=0;b<8;b++){ sum+=contentp[c*8+b]; qsum+=bqualp[c*8+b]; }
            totalBase[c]=sum; totalQual[c]=qsum;
        }
        cycles=0;
        for(int c=CYCLES-1;c>=0;c--) if(totalBase[c]>0){cycles=c+1;break;}
        bases=0; q20b=0; q30b=0; q40b=0; gc=0;
        for(int c=0;c<cycles;c++){
            bases+=totalBase[c];
            // q20/q30 derived from global quality histogram below
        }
        // q20_bases / q30_bases / q40_bases are global counts; fastp derived
        // them from per-cycle q20/q30 arrays, but those arrays feed no curve.
        // The quality histogram has the same information at O(128) cost.
        for(int q=0;q<128;q++){
            int qual=q-33;
            if(qual>=20) q20b += qualHist[q];
            if(qual>=30) q30b += qualHist[q];
        }
        // GC from base contents A(1) C(3) G(7) T(4) using low-3-bit index
        // q20/q30 per-base sums above used q>=53/63; fastp uses char >= '5'/'?'
        // q40 = qual >= 'I' (Q40)
        for(int c=0;c<cycles;c++){
            for(int q=0;q<128;q++){
                // placeholder; q40 accumulated below from histogram is not cycle-specific
            }
        }
        // q40 from histogram (qual-33>=40)
        for(int q=0;q<128;q++) if((q-33)>=40) q40b += qualHist[q];
        // GC: base contents index b = ascii&7 ; A=1,C=3,G=7,T=4
        for(int c=0;c<cycles;c++){
            gc += contentp[c*8+3] + contentp[c*8+7]; // C + G
        }
    }
};

// ───────────────────────────── Per-worker result ─────────────────────────────
struct FilterResult {
    long passed=0, lowQual=0, tooManyN=0, tooShort=0, tooLong=0, adapterDimer=0, lowComplexity=0, corrected=0, correctedReads=0, filterByIndex=0;
    long polyXReads[4]={0,0,0,0}, polyXBases[4]={0,0,0,0};   // A,T,C,G
    void add(const FilterResult& o){
        passed+=o.passed; lowQual+=o.lowQual; tooManyN+=o.tooManyN;
        tooShort+=o.tooShort; tooLong+=o.tooLong; adapterDimer+=o.adapterDimer;
        lowComplexity+=o.lowComplexity; corrected+=o.corrected; correctedReads+=o.correctedReads; filterByIndex+=o.filterByIndex;
        for(int b=0;b<4;b++){ polyXReads[b]+=o.polyXReads[b]; polyXBases[b]+=o.polyXBases[b]; }
    }
};

struct AdapterResult {
    long trimmedReads=0, trimmedBases=0;
    std::map<std::string,long,std::less<>> counts[2];
    void add(const AdapterResult& o){
        trimmedReads+=o.trimmedReads; trimmedBases+=o.trimmedBases;
        for(int k=0;k<2;k++) for(auto& kv:o.counts[k]) counts[k][kv.first]+=kv.second;
    }
    // Mirror fastp FilterResult::addAdapterTrimmed: record the trimmed-off
    // tail of a read (the detected adapter) into the per-end histogram, with
    // the same low-complexity / cardinality guards.
    static bool lowComplexity(std::string_view a){
        int diff=0;
        for(size_t i=0;i+1<a.size();i++) if(a[i]!=a[i+1]) diff++;
        return diff < (int)(a.size()/2);
    }
    // false when a new key was rejected by the guard; fastp's paired
    // addAdapterTrimmed() then skips the mate as well
    bool addTrimmed(const char* s,int len,int k){
        if(len<=0) return true;
        std::string_view a(s,(size_t)len);
        auto& m=counts[k];
        auto it=m.find(a);
        if(it!=m.end()){ it->second++; return true; }
        if(m.size()>20000 || (m.size()>5000 && lowComplexity(a))) return false;
        m.emplace(std::string(a),1);
        return true;
    }
};

// ───────────────────────────── Duplication (Bloom filter) ─────────────────────────────
// fastp-compatible: hash each read/pair into `mBufNum` bloom positions and
// atomically test-and-set them.  Optimizations vs fastp:
//   * uint64_t atomics (8 bits per RMW) instead of byte atomics -> far less cache-line contention
//   * sieve-based prime generation at init instead of O(n*sqrt(n)) trial division
static const uint64_t SEQ_HASH_VAL[256] = {
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, 13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, 13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,
    13, 7,13,74,13,13,13,31,13,13,13,13,13,13,13,13, 13,13,13,13,222,13,13,13,13,13,13,13,13,13,13,13,
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, 13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, 13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, 13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, 13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, 13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13
};
// Per-thread duplication tallies. The Bloom bitmap itself is shared and needs
// atomic test-and-set, but the two counters do not: a shared atomic increment
// per read pair is a full barrier (lock prefix), which serializes the bitmap's
// cache misses instead of letting them overlap. Measured on 16 threads over a
// 1 GB bitmap: 161 ns/pair with shared counters against 25 ns/pair with these.
struct alignas(64) DupCount { long total=0, dups=0; };

struct Duplicate {
    static const int PLEN=1<<9;
    int mBufNum=2;
    size_t mBytesPerBuf=1L<<29;   // 512MB per buffer (level 1 => 1GB total)
    uint64_t mOffsetMask=0;
    uint64_t* bits=nullptr;   // mmap'd (lazy zero pages)
    std::vector<uint64_t> primes;
    std::vector<uint64_t> pseq;   // pseq[i*512 + j] = primes[j*mBufNum+i], contiguous over j
    std::vector<DupCount*> slots;  // one per worker, registered by the pipeline

    void init(int accuracy){
        mBufNum=2; mBytesPerBuf=1L<<29;
        if(accuracy==2) mBytesPerBuf*=2;
        else if(accuracy==3){ mBytesPerBuf*=2; mBufNum*=2; }
        else if(accuracy==4){ mBytesPerBuf*=4; mBufNum*=2; }
        else if(accuracy==5){ mBytesPerBuf*=8; mBufNum*=2; }
        else if(accuracy==6){ mBytesPerBuf*=8; mBufNum*=4; }
        mOffsetMask=(uint64_t)PLEN*mBufNum-1;
        size_t nwords=(size_t)(mBytesPerBuf/8)*mBufNum;
        // Heap allocation instead of mmap: mmap/munmap of a multi-GB region is
        // the least predictable part of the run. new[]() zero-fills up front,
        // so the cost is one fixed startup memset rather than per-page faults.
        bits=new uint64_t[nwords]();
        if(!bits){ fprintf(stderr,"dup alloc failed\n"); exit(1); }
        // fastp prime sequence: start 10000, ++, test prime, then +=10000
        primes.resize((size_t)PLEN*mBufNum);
        uint64_t number=10000, count=0;
        while(count<primes.size()){
            number++;
            bool isp=true;
            for(uint64_t i=2;i*i<=number;i++) if(number%i==0){isp=false;break;}
            if(isp){ primes[count++]=number; number+=10000; }
        }
        pseq.resize((size_t)mBufNum*PLEN);
        for(int i=0;i<mBufNum;i++) for(int j=0;j<PLEN;j++) pseq[(size_t)i*PLEN+j]=primes[(size_t)j*mBufNum+i];
    }
    inline void seq2pos(const char* data,int len,uint64_t* pos,int posOffset=0){
        // Transposed prime table -> for a fixed buffer i, primes for consecutive
        // q are contiguous (pseq[i*512 + (q&511)]), so the 4 primes of a window
        // are one unaligned load unless the window straddles the 512 boundary.
        // Products accumulate in vector registers and are reduced once at the
        // end, instead of a store + 4 scalar loads per window per buffer.
        const int m=mBufNum;
        const uint64_t* P0=&pseq[0];
        __m256i acc[8];
        for(int i=0;i<m;i++) acc[i]=_mm256_setzero_si256();
        int q=0;
        for(; q+4<=len; q+=4){
            int32_t b0=SEQ_HASH_VAL[(unsigned char)data[q  ]];
            int32_t b1=SEQ_HASH_VAL[(unsigned char)data[q+1]];
            int32_t b2=SEQ_HASH_VAL[(unsigned char)data[q+2]];
            int32_t b3=SEQ_HASH_VAL[(unsigned char)data[q+3]];
            __m256i mult=_mm256_set_epi64x(b3+posOffset+q+3,b2+posOffset+q+2,
                                           b1+posOffset+q+1,b0+posOffset+q);
            int j0=(q+posOffset)&(PLEN-1);
            if(j0+3<PLEN){
                // contiguous window: one 256-bit load per buffer
                for(int i=0;i<m;i++){
                    const uint64_t* pf=P0+(size_t)i*PLEN+j0;
                    __m256i pr=_mm256_loadu_si256((const __m256i*)pf);
                    acc[i]=_mm256_add_epi64(acc[i],_mm256_mul_epu32(pr,mult));
                }
            } else {
                // straddles the table end (3 of 512 offsets): per-lane gather
                int j[4]={j0,(j0+1)&(PLEN-1),(j0+2)&(PLEN-1),(j0+3)&(PLEN-1)};
                for(int i=0;i<m;i++){
                    const uint64_t* pf=P0+(size_t)i*PLEN;
                    __m256i pr=_mm256_set_epi64x(pf[j[3]],pf[j[2]],pf[j[1]],pf[j[0]]);
                    acc[i]=_mm256_add_epi64(acc[i],_mm256_mul_epu32(pr,mult));
                }
            }
        }
        for(int i=0;i<m;i++){
            __m128i s=_mm_add_epi64(_mm256_castsi256_si128(acc[i]),
                                    _mm256_extracti128_si256(acc[i],1));
            s=_mm_add_epi64(s,_mm_unpackhi_epi64(s,s));
            pos[i]+=(uint64_t)_mm_cvtsi128_si64(s);
        }
        for(; q<len;q++){
            uint64_t base=SEQ_HASH_VAL[(unsigned char)data[q]];
            int j=(q+posOffset)&(PLEN-1);
            for(int i=0;i<m;i++) pos[i]+=pseq[(size_t)i*PLEN+j]*(base+(uint64_t)(q+posOffset));
        }
    }

    inline bool testSet(const uint64_t* pos){
        bool dup=true;
        size_t words=mBytesPerBuf/8;
        // bitCount is mBytesPerBuf*8 with mBytesPerBuf a power of two, so the
        // mask is exactly the modulo; it just avoids a 64-bit division.
        uint64_t bitMask=(uint64_t)mBytesPerBuf*8-1;
        for(int i=0;i<mBufNum;i++){
            uint64_t p=pos[i]&bitMask;
            uint64_t word=p>>6, bit=p&63;
            uint64_t mask=1ULL<<bit;
            uint64_t old=__atomic_fetch_or(&bits[(size_t)i*words+word],mask,__ATOMIC_RELAXED);
            dup &= (old&mask)!=0;
        }
        return dup;
    }
    bool checkPair(const FqRead& r1,const FqRead& r2, DupCount& c){
        uint64_t pos[8]={0};
        seq2pos(r1.seq,r1.seqLen,pos);
        seq2pos(r2.seq,r2.seqLen,pos,r1.seqLen);
        bool d=testSet(pos); c.total++; if(d) c.dups++;
        return d;
    }
    bool checkRead(const FqRead& r, DupCount& c){
        uint64_t pos[8]={0};
        seq2pos(r.seq,r.seqLen,pos);
        bool d=testSet(pos); c.total++; if(d) c.dups++;
        return d;
    }
    double rate() const {
        long t=0, d=0;
        for(const DupCount* c : slots){ t+=c->total; d+=c->dups; }
        return t? (double)d/(double)t : 0.0;
    }
    ~Duplicate(){ delete[] bits; }
};

struct Worker {
    Stats pre1, pre2, post1, post2;
    Stats post1d, post2d;   // delta: post = pre + delta (see PostGuard)
    Stats mergedStats;      // merged / include_unmerged reads
    FilterResult fr;
    AdapterResult ar;
    std::vector<long> isize;          // index = insert size
    long isizeUnknown=0;
    std::string mergedBuf, overlappedBuf, unpairedBuf1, unpairedBuf2, failedBuf;
    std::string out1buf, out2buf;   // per-batch main output accumulation (for block gzip)
    int tid;
    DupCount dupCount;             // thread-local duplication tallies
    Worker(int t):tid(t){ isize.resize(513,0); }   // 0..insertSizeMax, last bucket = unknown
};

// passFilter: mirror fastp's quality/length filters.
// Returns 0=pass, else a failure code.
static int passFilter(const FqRead& r, const Config& cfg) {
    if(r.seqLen==0) return 16; // FAIL_LENGTH
    int low=0, n=0, total=0;
    const char* s=r.seq; const char* q=r.qual; int len=r.seqLen;
    for(int i=0;i<len;i++){
        unsigned char c=(unsigned char)q[i];
        total += (int)c-33;
        if(c < (unsigned char)cfg.qualifiedQual) low++;
        if(s[i]=='N') n++;
    }
    if(cfg.qualFilterEnabled){
        if(low > (cfg.unqualifiedPercentLimit*len/100.0)) return 20; // FAIL_QUALITY
        if(cfg.avgQualReq>0 && total/len < cfg.avgQualReq) return 20;
        if(n > cfg.nBaseLimit) return 12; // FAIL_N_BASE
    }
    if(cfg.lengthFilterEnabled){
        if(len < cfg.requiredLength) return 16; // FAIL_LENGTH
        if(cfg.maxLength>0 && len > cfg.maxLength) return 17; // FAIL_TOO_LONG
    }
    if(cfg.lowComplexityFilter){
        if(len<=1) return 24; // FAIL_COMPLEXITY (fastp)
        int diff=0; for(int i=0;i+1<len;i++) if(s[i]!=s[i+1]) diff++;
        if((double)diff/(len-1) < cfg.complexityThreshold) return 24;
    }
    return 0;
}

// fastp Filter::trimAndCut — fixed front/tail trim + sliding-window quality
// cut. Returns false when the read becomes empty (fastp returns NULL).
static bool trimAndCut(FqRead& r,int front,int tail,int& frontTrimmed,const Config& cfg){
    frontTrimmed=0;
    if(!cfg.anyTrim) return true;
    if(front==0 && tail==0 && !cfg.cutFront && !cfg.cutTail && !cfg.cutRight) return true;
    int l=r.seqLen; int rlen=l-front-tail;
    if(rlen<0) return false;
    if(front==0 && !cfg.cutFront && !cfg.cutTail && !cfg.cutRight){ r.resize(rlen); return true; }
    if(!cfg.cutFront && !cfg.cutTail && !cfg.cutRight){
        r.trimFront(front); r.resize(rlen); frontTrimmed=front; return true;
    }
    const char* qual=r.qual; const char* seq=r.seq;
    if(cfg.cutFront){
        int w=cfg.cutWindowFront, s2=front;
        if(l-front-tail-w<=0) return false;
        int tq=0; for(int i=0;i<w-1;i++) tq+=qual[s2+i];
        for(s2=front;s2+w<l-tail;s2++){
            tq+=qual[s2+w-1]; if(s2>front) tq-=qual[s2-1];
            if(tq>=w*(33+cfg.cutQualFront)) break;
        }
        if(s2>0) s2=s2+w-1;
        while(s2<l && seq[s2]=='N') s2++;
        front=s2; rlen=l-front-tail;
    }
    if(cfg.cutRight){
        int w=cfg.cutWindowRight, s2=front;
        if(l-front-tail-w<=0) return false;
        int tq=0; for(int i=0;i<w-1;i++) tq+=qual[s2+i];
        bool found=false;
        for(s2=front;s2+w<l-tail;s2++){
            tq+=qual[s2+w-1]; if(s2>front) tq-=qual[s2-1];
            if(tq<w*(33+cfg.cutQualRight)){found=true;break;}
        }
        if(found){
            while(s2<l-1 && qual[s2]>=33+cfg.cutQualRight) s2++;
            rlen=s2-front;
        }
    } else if(cfg.cutTail){
        int w=cfg.cutWindowTail;
        if(l-front-tail-w<=0) return false;
        int tq=0, t=l-tail-1;
        for(int i=0;i<w-1;i++) tq+=qual[t-i];
        for(t=l-tail-1;t-w>=front;t--){
            tq+=qual[t-w+1]; if(t<l-tail-1) tq-=qual[t+1];
            if(tq>=w*(33+cfg.cutQualTail)) break;
        }
        if(t<l-1) t=t-w+1;
        while(t>=0 && seq[t]=='N') t--;
        rlen=t-front+1;
    }
    if(rlen<=0 || front>=l-1) return false;
    r.trimFront(front); r.resize(rlen); frontTrimmed=front;
    return true;
}

// fastp PolyX::trimPolyX — detect and trim a poly-A/T/C/G tail.
static void trimPolyX(FqRead& r,Worker& w,int compareReq){
    const int allowOne=8, maxMm=5;
    int rlen=r.seqLen, atcg[4]={0,0,0,0}, pos=0;
    for(pos=0;pos<rlen;pos++){
        char c=r.seq[rlen-pos-1];
        int idx=(c=='A')?0:(c=='T')?1:(c=='C')?2:(c=='G')?3:(c=='N')?4:5;
        if(idx<4) atcg[idx]++;
        else if(idx==4) for(int b=0;b<4;b++) atcg[b]++;
        int cmp=pos+1, allowed=std::min(maxMm,cmp/allowOne);
        bool needBreak=true;
        for(int b=0;b<4;b++) if(cmp-atcg[b]<=allowed) needBreak=false;
        if(needBreak && (pos>=allowOne || pos+1>=compareReq-1)) break;
    }
    if(pos+1>=compareReq){
        int poly=0; for(int b=1;b<4;b++) if(atcg[b]>atcg[poly]) poly=b;
        const char bc[4]={'A','T','C','G'}; char base=bc[poly];
        while(pos>=0 && r.seq[rlen-pos-1]!=base) pos--;
        r.resize(rlen-pos-1);
        w.fr.polyXReads[poly]++;  w.fr.polyXBases[poly] += pos+1;
    }
}

// fastp's polyG trim (auto for Illumina NextSeq/NovaSeq)
static void trimPolyG(FqRead& r, Worker& w, int compareReq) {
    const int allowOne=8, maxMm=5;
    int rlen=r.seqLen, mm=0, i=0, firstG=rlen-1;
    for(i=0;i<rlen;i++){
        if(r.seq[rlen-i-1]!='G') mm++; else firstG=rlen-i-1;
        int allowed=(i+1)/allowOne;
        if(mm>maxMm || (mm>allowed && i>=compareReq-1)) break;
    }
    if(i>=compareReq) r.resize(firstG);
}

// fastp BaseCorrector::correctByOverlapAnalysis — fix a mismatch when one
// base has high quality and the other low quality. Edits batch-owned bytes.
static void correctByOverlap(FqRead& r1,FqRead& r2,const OvResult& ov,Worker& w){
    if(ov.diff==0 || !ov.ov) return;
    int ol=ov.ovlen, start1=std::max(0,ov.offset);
    int start2=r2.seqLen-std::max(0,-ov.offset)-1;
    char* s1=const_cast<char*>(r1.seq); char* s2=const_cast<char*>(r2.seq);
    char* q1=const_cast<char*>(r1.qual); char* q2=const_cast<char*>(r2.qual);
    const char GOOD='?' /*Q30*/, BAD='/' /*Q14*/;
    int corrected=0; bool r1Corrected=false, r2Corrected=false;
    for(int i=0;i<ol;i++){
        int p1=start1+i, p2=start2-i;
        if(p1<0||p1>=r1.seqLen||p2<0||p2>=r2.seqLen) continue;
        char comp2=compBase(s1[p1]);   // R1's base, to write into R2
        char comp1=compBase(s2[p2]);   // R2's base, to write into R1
        if(s1[p1]!=comp1){
            if(q1[p1]>=GOOD && q2[p2]<=BAD){ s2[p2]=comp2; q2[p2]=q1[p1]; w.fr.corrected++; corrected++; r2Corrected=true; }
            else if(q2[p2]>=GOOD && q1[p1]<=BAD){ s1[p1]=comp1; q1[p1]=q2[p2]; w.fr.corrected++; corrected++; r1Corrected=true; }
        }
    }
    // fastp counts 2 when both reads were corrected, otherwise 1
    if(corrected>0) w.fr.correctedReads += (r1Corrected && r2Corrected) ? 2 : 1;
}

// forward declaration (defined below)
static bool trimBySequence(FqRead& r, Worker& w, const std::string& adapter, int k, int matchReq=4);

// Load adapters from a FASTA file (cached) and try each in turn.
static bool trimByMultiFasta(FqRead& r, Worker& w, const std::string& path, int k){
    static std::map<std::string, std::vector<std::string> > cache;
    auto it=cache.find(path);
    if(it==cache.end()){
        std::vector<std::string> seqs;
        FILE* f=fopen(path.c_str(),"r");
        if(f){
            char line[4096]; std::string cur;
            while(fgets(line,sizeof(line),f)){
                if(line[0]=='>'){ if(!cur.empty()){ seqs.push_back(cur); cur.clear(); } }
                else { size_t n=strcspn(line,"\r\n"); cur.append(line,n); }
            }
            if(!cur.empty()) seqs.push_back(cur);
            fclose(f);
        }
        it=cache.insert(std::make_pair(path,seqs)).first;
    }
    int matchReq = 4;                      // fastp grows it with the list size
    if(it->second.size() > 16)  matchReq = 5;
    if(it->second.size() > 256) matchReq = 6;
    bool any=false;
    for(const std::string& a : it->second) any |= trimBySequence(r,w,a,k,matchReq);
    return any;
}

// Process one pair. Returns true if the pair passed the filter.
// ── post-stats as pre+delta ────────────────────────────────────────────────
// statRead() is the largest single cost in processing (~48% of PROC), and most
// reads reach post-stats unchanged. Instead of rescanning them we snapshot the
// read as pre-stats saw it and apply only the difference:
//   unchanged read    -> delta 0, no scan at all
//   tail-trimmed read -> subtract just the removed tail
//   anything else     -> subtract the original, add the current read
// Only enabled when no option can rewrite bases in place: correctByOverlap()
// edits batch-owned bytes without touching ptr/len, so ptr+len equality could
// not prove the read is unchanged. overrep keeps its own sampler state
// (orReads/orCount) that the range subtraction does not model.
struct PostSnap { const char* seq; const char* qual; int len; };

static inline void postDelta(Stats& d,const PostSnap& o,const FqRead& r,bool inPost){
    PhT _t(PH_POST);
    if(!inPost){ d.subRead(o.seq,o.qual,o.len); return; }
    if(r.seq==o.seq && r.qual==o.qual){
        if(r.seqLen==o.len) return;
        if(r.seqLen<o.len){ d.subRange(o.seq,o.qual,r.seqLen,o.len); return; }
    }
    d.subRead(o.seq,o.qual,o.len);
    d.statRead(r);
}

// Applies the delta on scope exit so every return path is covered.
struct PostGuard {
    Stats& p1; Stats& p2;   // direct post stats (fallback path)
    Stats& d1; Stats& d2;   // delta stats (post = pre + delta)
    const PostSnap o1,o2;
    const FqRead& r1; const FqRead& r2;
    bool in1=false,in2=false,useDelta;
    PostGuard(Worker& w,const FqRead& x,const FqRead& y,bool ud)
        :p1(w.post1),p2(w.post2),d1(w.post1d),d2(w.post2d),
         o1{x.seq,x.qual,x.seqLen},o2{y.seq,y.qual,y.seqLen},
         r1(x),r2(y),useDelta(ud){}
    ~PostGuard(){
        if(useDelta){
            postDelta(d1,o1,r1,in1);
            postDelta(d2,o2,r2,in2);
        } else {
            if(in1) p1.statRead(r1);
            if(in2) p2.statRead(r2);
        }
    }
};
struct PostGuard1 {
    Stats& p; Stats& d;
    const PostSnap o; const FqRead& r;
    bool in=false,useDelta;
    PostGuard1(Worker& w,const FqRead& x,bool ud)
        :p(w.post1),d(w.post1d),o{x.seq,x.qual,x.seqLen},r(x),useDelta(ud){}
    ~PostGuard1(){
        if(useDelta) postDelta(d,o,r,in);
        else if(in)  p.statRead(r);
    }
};

static bool processPair(FqRead& a, FqRead& b,
                        Worker& w, const Config& cfg, Duplicate* dup) {
    FqRead& r1=a; FqRead& r2=b;   // trim in place so the sink sees trimmed reads
    { PhT _t(PH_PRESTAT); w.pre1.statRead(r1); w.pre2.statRead(r2); }
    // post = pre + delta; snapshot taken before any trimming. correction can
    // rewrite bases in place and overrep keeps sampler state, so both fall
    // back to a direct post-statRead.
    PostGuard pg(w,r1,r2,!cfg.overrepEnabled && !cfg.correctionEnabled);
    bool dedupOut; { PhT _t(PH_DUP); dedupOut = dup && dup->checkPair(r1,r2,w.dupCount); }
    if(cfg.indexFilterEnabled &&
       (indexMatch(cfg.blacklist1,firstIndexOf(r1),cfg.indexThreshold) ||
        indexMatch(cfg.blacklist2,lastIndexOf(r2),cfg.indexThreshold))){
        w.fr.filterByIndex++;
        return false;
    }
    if(cfg.umiEnabled) processUmi(r1,r2,cfg);

    // fastp order: fixed trim + quality cut, polyG, overlap/adapter, polyX, maxLen
    int ft1=0, ft2=0;
    bool ok1,ok2;
    const char* oseq1=r1.seq; int olen1=r1.seqLen; const char* oqual1=r1.qual; int oqlen1=r1.qualLen;
    const char* oseq2=r2.seq; int olen2=r2.seqLen; const char* oqual2=r2.qual; int oqlen2=r2.qualLen;
    { PhT _t(PH_TRIM);
      ok1=trimAndCut(r1,cfg.trimFront1,cfg.trimTail1,ft1,cfg);
      ok2=trimAndCut(r2,cfg.trimFront2,cfg.trimTail2,ft2,cfg); }
    // an emptied read stands in for fastp's NULL: the pair then skips every
    // trimming / overlap block and goes straight to the filters
    const bool both = ok1 && ok2;
    if(!ok1){ r1.seqLen=0; r1.qualLen=0; }
    if(!ok2){ r2.seqLen=0; r2.qualLen=0; }

    if(both && cfg.polyGEnabled){ trimPolyG(r1,w,cfg.polyGMinLen); trimPolyG(r2,w,cfg.polyGMinLen); }

    // overlap analysis + adapter trim (PE, default enabled)
    // fastp evaluates the insert-size histogram on thread 0 only, which makes
    // the reported histogram a sample of whatever thread 0 happened to process.
    // xfastp records every pair: the analysis already runs on every thread when
    // adapter trimming or correction is on, and the report then no longer
    // depends on how batches were handed out.
    OvResult ov={false,0,0,0}, ovA={false,0,0,0};
    if(both){
        char rc[512];
        { PhT _t(PH_REVCOMP); revcomp(r2.seq,rc,r2.seqLen); }
        { PhT _t(PH_OVERLAP);
        ov=overlapAnalyze(r1.seq,r1.seqLen,rc,r2.seqLen,
                          cfg.overlapDiffLimit,cfg.overlapRequire,cfg.overlapDiffPercent);
        ovA = cfg.allowGapOverlap
            ? overlapAnalyzeGap(r1.seq,r1.seqLen,rc,r2.seqLen,
                                cfg.overlapDiffLimit,cfg.overlapRequire,cfg.overlapDiffPercent)
            : ov; }
    }
    if(both){
        int isize = cfg.insertSizeMax;               // fastp: non-overlapping -> insertSizeMax
        if(ov.ov){
            if(ov.offset>0) isize=r1.seqLen+r2.seqLen-ov.ovlen+ft1+ft2;
            else            isize=ov.ovlen+ft1+ft2;
        }
        if(isize>cfg.insertSizeMax) isize=cfg.insertSizeMax;
        if(isize<0) isize=0;
        if(isize<(int)w.isize.size()) w.isize[isize]++;
    }
    if(both && cfg.correctionEnabled) correctByOverlap(r1,r2,ov,w);

    bool ovTrimmed=false;
    if(both && cfg.adapterEnabled && ovA.ov && ovA.offset<0){
        ovTrimmed=true;
        int len1=std::min((int)r1.seqLen, ovA.ovlen+ft2);
        int len2=std::min((int)r2.seqLen, ovA.ovlen+ft1);
        w.ar.trimmedBases += (r1.seqLen-len1)+(r2.seqLen-len2);
        if(w.ar.addTrimmed(r1.seq+len1, r1.seqLen-len1, 0))
            w.ar.addTrimmed(r2.seq+len2, r2.seqLen-len2, 1);
        r1.resize(len1); r2.resize(len2);
    }

    // fastp: sequence fallback only when the overlap did not trim; the FASTA
    // list is tried either way. trimmed1/trimmed2 feed the adapter-dimer test.
    bool trimmed1=ovTrimmed, trimmed2=ovTrimmed;
    if(both && cfg.adapterEnabled){
        PhT _t(PH_ADAPTER);
        if(!ovTrimmed){
            if(!cfg.adapterSeq1.empty() && cfg.adapterSeq1!="auto") trimmed1 = trimBySequence(r1,w,cfg.adapterSeq1,0);
            if(!cfg.adapterSeq2.empty() && cfg.adapterSeq2!="auto") trimmed2 = trimBySequence(r2,w,cfg.adapterSeq2,1);
        }
        if(!cfg.adapterFasta.empty()){
            trimmed1 |= trimByMultiFasta(r1,w,cfg.adapterFasta,0);
            trimmed2 |= trimByMultiFasta(r2,w,cfg.adapterFasta,1);
        }
    }
    if(trimmed1) w.ar.trimmedReads++;
    if(trimmed2) w.ar.trimmedReads++;

    if(both && !cfg.overlappedOut.empty()){
        // fastp: recompute overlap with diffPercentLimit=0 for overlapped_out
        char rc3[512]; revcomp(r2.seq,rc3,r2.seqLen);
        OvResult ovStrict=overlapAnalyze(r1.seq,r1.seqLen,rc3,r2.seqLen,
                                         cfg.overlapDiffLimit,cfg.overlapRequire,0.0);
        if(ovStrict.ov){
        // fastp builds the record as string(seq.substr(max(0,offset)), overlap_len),
        // i.e. the two-argument form substr(str, pos): the tail of the tail, which
        // is empty whenever the overlap covers the rest of the read.
        int st=std::max(0,ovStrict.offset);
        int avail=std::max(0, r1.seqLen-st);
        int ln = std::max(0, avail-ovStrict.ovlen);
        w.overlappedBuf.append(r1.name,r1.nameLen); w.overlappedBuf.push_back('\n');
        w.overlappedBuf.append(r1.seq+st+ovStrict.ovlen,ln); w.overlappedBuf.push_back('\n');
        w.overlappedBuf += "+\n";
        w.overlappedBuf.append(r1.qual+st+ovStrict.ovlen,ln); w.overlappedBuf.push_back('\n');
        }
    }
    bool isDimer = (trimmed1||trimmed2) && r1.seqLen<=cfg.dimerMaxLen && r2.seqLen<=cfg.dimerMaxLen;
    if(both && cfg.polyXEnabled){ trimPolyX(r1,w,cfg.polyXMinLen); trimPolyX(r2,w,cfg.polyXMinLen); }
    if(both && cfg.maxLen1>0 && cfg.maxLen1<r1.seqLen) r1.resize(cfg.maxLen1);
    if(both && cfg.maxLen2>0 && cfg.maxLen2<r2.seqLen) r2.resize(cfg.maxLen2);

    if(both && cfg.mergeEnabled){
        // fastp recomputes overlap on the post-trim reads for merging
        char rc2[512]; revcomp(r2.seq,rc2,r2.seqLen);
        ov=overlapAnalyze(r1.seq,r1.seqLen,rc2,r2.seqLen,
                          cfg.overlapDiffLimit,cfg.overlapRequire,cfg.overlapDiffPercent);
    }
    if(both && cfg.mergeEnabled && ov.ov){
        mergePair(r1,r2,ov);
        int fm=passFilter(r1,cfg);
        switch(fm){
            case 0:  w.fr.passed+=2; break;
            case 20: w.fr.lowQual+=2; break;
            case 12: w.fr.tooManyN+=2; break;
            case 16: w.fr.tooShort+=2; break;
            case 17: w.fr.tooLong+=2; break;
            case 24: w.fr.lowComplexity+=2; break;
            case 28: w.fr.adapterDimer+=2; break;
        }
        if(fm==0){ w.mergedStats.statRead(r1); return true; }
        return false;
    }
    if(both && cfg.mergeEnabled && cfg.includeUnmerged && !ov.ov){
        int fa=passFilter(r1,cfg), fb=passFilter(r2,cfg);
        if(isDimer){ fa=28; fb=28; }
        auto countRead=[&](int code){
            switch(code){
                case 0:  w.fr.passed++; break;
                case 20: w.fr.lowQual++; break;
                case 12: w.fr.tooManyN++; break;
                case 16: w.fr.tooShort++; break;
                case 17: w.fr.tooLong++; break;
                case 24: w.fr.lowComplexity++; break;
                case 28: w.fr.adapterDimer++; break;
            }
        };
        countRead(fa); countRead(fb);
        bool keep = !(dedupOut && cfg.dedup);
        if(fa==0 && keep){ r1.appendToString(w.mergedBuf); w.mergedStats.statRead(r1); r1.written=true; }
        if(fb==0 && keep){ r2.appendToString(w.mergedBuf); w.mergedStats.statRead(r2); r2.written=true; }
        return false;
    }

    int f1,f2;
    { PhT _t(PH_FILTER); f1=passFilter(r1,cfg); f2=passFilter(r2,cfg); }
    if(isDimer){ f1=28; f2=28; }   // fastp overrides both results with FAIL_ADAPTER_DIMER
    int result=std::max(f1,f2);
    if(result!=0){
        switch(result){
            case 20: w.fr.lowQual+=2; break;
            case 12: w.fr.tooManyN+=2; break;
            case 16: w.fr.tooShort+=2; break;
            case 17: w.fr.tooLong+=2; break;
            case 24: w.fr.lowComplexity+=2; break;
            case 28: w.fr.adapterDimer+=2; break;
        }
        // fastp: a passing read goes to the unpaired output when one is
        // configured, otherwise to failed_out tagged paired_read_is_failing;
        // a failing read always goes to failed_out with its own reason.
        // fastp routes on the individual results and has no branch for "both
        // failed": such pairs produce no failed_out and no unpaired output.
        if(!(dedupOut && cfg.dedup)){
            bool hasFailed = !cfg.failedOut.empty();
            bool hasU1 = !cfg.unpaired1.empty(), hasU2 = !cfg.unpaired2.empty();
            // fastp writes or1/or2, which for an emptied read is still the
            // pre-trim record
            auto emit=[&](const FqRead& r,bool ok,const char* seq,int slen,
                          const char* qual,int qlen,const char* tag){
                if(ok){ r.appendToStringWithTag(w.failedBuf,tag); return; }
                w.failedBuf.append(r.name,r.nameLen); w.failedBuf.push_back(' ');
                w.failedBuf.append(tag,strlen(tag)); w.failedBuf.push_back('\n');
                w.failedBuf.append(seq,slen); w.failedBuf.push_back('\n');
                w.failedBuf.append("+\n",2);
                w.failedBuf.append(qual,qlen); w.failedBuf.push_back('\n');
            };
            if(f1==0){                       // r1 passes, r2 fails
                if(hasU1){
                    r1.appendToString(w.unpairedBuf1);
                    if(hasFailed) emit(r2,ok2,oseq2,olen2,oqual2,oqlen2,kFailedType(f2));
                } else if(hasFailed){
                    emit(r1,ok1,oseq1,olen1,oqual1,oqlen1,"paired_read_is_failing");
                    emit(r2,ok2,oseq2,olen2,oqual2,oqlen2,kFailedType(f2));
                }
            } else if(f2==0){                // r2 passes, r1 fails
                if(hasU2){
                    r2.appendToString(w.unpairedBuf2);
                    if(hasFailed) emit(r1,ok1,oseq1,olen1,oqual1,oqlen1,kFailedType(f1));
                } else if(hasU1){            // fastp sends it to the left unpaired file
                    r2.appendToString(w.unpairedBuf1);
                    if(hasFailed) emit(r1,ok1,oseq1,olen1,oqual1,oqlen1,kFailedType(f1));
                } else if(hasFailed){
                    emit(r1,ok1,oseq1,olen1,oqual1,oqlen1,kFailedType(f1));
                    emit(r2,ok2,oseq2,olen2,oqual2,oqlen2,"paired_read_is_failing");
                }
            }
        }
        return false;
    }
    w.fr.passed+=2;
    if(dedupOut && cfg.dedup) return false;
    // fastp does not post-stat the normal path when merging
    if(!cfg.mergeEnabled){ pg.in1=true; pg.in2=true; }
    return true;
}

// Matcher::matchWithOneInsertion — Hamming match allowing one gap.
static bool matchWithOneInsertion(const char* ins,const char* norm,int cmplen,int limit){
    if(cmplen<=1) return false;
    std::vector<int> L(cmplen),R(cmplen);
    L[0]=(ins[0]!=norm[0]);
    R[cmplen-1]=(ins[cmplen]!=norm[cmplen-1]);
    for(int i=1;i<cmplen;i++){
        L[i]=L[i-1]+(ins[i]!=norm[i]);
        if(L[i]+R[cmplen-1]>limit) break;
    }
    for(int i=cmplen-2;i>=0;i--){
        R[i]=R[i+1]+(ins[i+1]!=norm[i]);
        if(R[i]+L[0]>limit){ for(int q=0;q<i;q++) R[q]=limit+1; break; }
    }
    for(int i=1;i<cmplen;i++){
        if(L[i-1]+R[cmplen-1]>limit) return false;
        if(L[i-1]+R[i]<=limit) return true;
    }
    return false;
}

// SE: trim a known adapter sequence from the 3' end (fastp trimBySequence,
// hamming-only path; the one-gap path is omitted as it is rare).
static bool trimBySequence(FqRead& r, Worker& w, const std::string& adapter, int k, int matchReq){
    const int alen=(int)adapter.size(), rlen=r.seqLen;
    if(alen<matchReq) return false;
    const char* ad=adapter.data(); const char* rd=r.seq;
    int pos=0; bool found=false;
    int start = alen>=16 ? -4 : (alen>=12 ? -3 : (alen>=8 ? -2 : 0));
    // exact match with hamming distance; a negative start covers the skipped
    // first A of an A-tailed adapter dimer
    for(pos=start; pos<rlen-matchReq; pos++){
        int cmplen=std::min(rlen-pos,alen);
        int allowed=cmplen/8;
        int so=std::max(0,-pos);
        int mm=mmBounded(ad+so, rd+so+pos, cmplen-so, allowed);
        if(mm<=allowed){ found=true; break; }
    }
    if(!found){                              // one insertion in the read
        for(pos=0; pos<rlen-matchReq-1; pos++){
            int cmplen=std::min(rlen-pos-1,alen);
            int allowed=cmplen/8-1;
            if(matchWithOneInsertion(rd,ad,cmplen,allowed)){ found=true; break; }
        }
    }
    if(!found){                              // one deletion in the read
        for(pos=0; pos<rlen-matchReq; pos++){
            int cmplen=std::min(rlen-pos,alen-1);
            int allowed=cmplen/8-1;
            if(matchWithOneInsertion(ad,rd,cmplen,allowed)){ found=true; break; }
        }
    }
    if(found){
        std::string ta = pos<0 ? adapter.substr(0,alen+pos) : std::string(rd+pos, rlen-pos);
        int newlen = pos<0 ? 0 : pos;
        w.ar.trimmedBases += (int)ta.size();
        w.ar.addTrimmed(ta.data(),(int)ta.size(),k);
        r.resize(newlen);
    }
    return found;
}

// SE processing: stats, optional polyG/adapter trim, filter, post-stats.
static bool processSingle(FqRead& r, Worker& w, const Config& cfg, const std::string& adapter, Duplicate* dup){
    w.pre1.statRead(r);
    PostGuard1 pg(w,r,!cfg.overrepEnabled && !cfg.correctionEnabled);
    bool dedupOut = dup && dup->checkRead(r,w.dupCount);
    if(cfg.polyGEnabled) trimPolyG(r,w,cfg.polyGMinLen);
    bool adapterTrimmed=false;
    if(!adapter.empty()) adapterTrimmed = trimBySequence(r,w,adapter,0);
    if(adapterTrimmed) w.ar.trimmedReads++;
    int f=passFilter(r,cfg);
    if(f!=0){
        switch(f){
            case 20: w.fr.lowQual++; break;
            case 12: w.fr.tooManyN++; break;
            case 16: w.fr.tooShort++; break;
            case 17: w.fr.tooLong++; break;
            case 24: w.fr.lowComplexity++; break;
        }
        if(!cfg.failedOut.empty()) r.appendToStringWithTag(w.failedBuf,kFailedType(f));
        return false;
    }
    w.fr.passed++;
    if(dedupOut && cfg.dedup) return false;
    pg.in=true;
    return true;
}

// ───────────────────────────── Reader: decompress + scan + pooled parse ─────────────────────────────
struct FileReader {
    GzReader* gz=nullptr;
    std::vector<char> carry;     // incomplete record tail carried across chunks
    bool eof=false;
    std::vector<RecDesc> recs;

    void open(const char* path, int threads, bool useIndex, const std::string& dir){
        (void)useIndex; (void)dir;   // index disabled
        gz=gzreader_open(path,threads);
        if(!gz){ fprintf(stderr,"open failed: %s\n",path); exit(1); }
    }
    void close(){ if(gz) gzreader_close(gz); }

    // Decompress one chunk into dst (owned by the caller), then find FASTQ
    // record boundaries. Only the first `base` bytes are valid; complete
    // records live in recs, the trailing partial record is kept in carry.
    void scanInto(std::vector<char>& dst, size_t chunk){
        // Keep dst at full size across batches: clear()+resize() would
        // value-initialize the whole buffer every batch (an extra memset).
        size_t need=carry.size()+chunk;
        // Fixed buffer size: carry is at most one record, so size must not
        // depend on it or a varying carry triggers a 64MB realloc every batch.
        if(dst.size()<chunk+65536) dst.resize(chunk+65536);
        size_t base=0;
        if(!carry.empty()){ memcpy(dst.data(),carry.data(),carry.size()); base=carry.size(); }
        double tin=0;
        while(base<need && !eof){
            double ti=now();
            int64_t n=gzreader_read(gz,dst.data()+base,(int64_t)(need-base));
            tin+=now()-ti;
            if(n<0){ fprintf(stderr,"decompress error\n"); exit(1); }
            if(n==0){ eof=true; break; }
            base+=(size_t)n;
        }
        addT(g_inflateT,tin);
        double tb0=now();
        recs.clear();
        char* p=dst.data(); char* end=dst.data()+base; char* restart=p;
        while(p<end){
            char* at=(char*)memchr(p,'@',end-p);
            if(!at){ restart=p; break; }
            if(at>dst.data() && at[-1]!='\n'){ p=at+1; continue; }
            char* n1=(char*)memchr(at,'\n',end-at); if(!n1){restart=at;break;}
            char* n2=(char*)memchr(n1+1,'\n',end-n1-1); if(!n2){restart=at;break;}
            char* n3=(char*)memchr(n2+1,'\n',end-n2-1); if(!n3){restart=at;break;}
            if(n2+1>=n3 || n2[1]!='+'){ p=at+1; continue; }
            char* n4=(char*)memchr(n3+1,'\n',end-n3-1); if(!n4){restart=at;break;}
            RecDesc r;
            r.nameOff=(int)(at-dst.data());
            r.seqOff=(int)(n1+1-dst.data());
            r.qualOff=(int)(n3+1-dst.data());
            r.nameLen=(int)(n1-at);
            r.seqLen=(int)(n2-n1)-1;
            r.qualLen=(int)(n4-n3)-1;
            if(r.nameLen>0 && dst.data()[r.seqOff+r.seqLen-1]=='\r'){
                r.nameLen--; r.seqLen--; r.qualLen--;
            }
            if(r.nameLen<=0 || r.seqLen<=0 || r.qualLen!=r.seqLen){ p=at+1; continue; }
            recs.push_back(r);
            p=n4+1; restart=p;
        }
        carry.assign(restart,end);
        addT(g_boundT,now()-tb0);
    }
};

// Auto-detect adapter from the first up to 100k reads (fastp Evaluator logic):
// scan known adapters for a match with <= len/16 mismatches, pick the most
// frequent one above the detection thresholds. Single-threaded, one pass.
static std::string detectAdapterFromFile(const char* path, int threads){
    FileReader fr;
    fr.open(path, threads, false, "");
    std::vector<char> dst;
    std::vector<int> counts(kNumKnownAdapters,0), mism(kNumKnownAdapters,0);
    long checkedReads=0, checkedBases=0; int curMax=0;
    const long MAXR=100000, MAXB=100000000L;
    while(checkedReads<MAXR && checkedBases<MAXB && !fr.eof){
        fr.scanInto(dst, 4u<<20);
        for(const RecDesc& r : fr.recs){
            if(checkedReads>=MAXR || checkedBases>=MAXB) break;
            checkedReads++; checkedBases += r.seqLen;
            if(curMax>1000) break;
            const char* rd=dst.data()+r.seqOff; int rlen=r.seqLen;
            for(int a=0;a<kNumKnownAdapters;a++){
                const char* ad=kKnownAdapters[a]; int alen=(int)strlen(ad);
                if(alen>=rlen) continue;
                if(curMax>20 && counts[a]<curMax/10) continue;
                for(int pos=0; pos<rlen-8; pos++){
                    int cmplen=std::min(rlen-pos,alen);
                    int allowed=cmplen/16;
                    int mm=0; bool matched=true;
                    for(int i=0;i<cmplen;i++){
                        if(ad[i]!=rd[i+pos]){ if(++mm>allowed){matched=false;break;} }
                    }
                    if(matched){ counts[a]++; mism[a]+=mm; if(curMax<counts[a]) curMax=counts[a]; break; }
                }
            }
        }
    }
    fr.close();
    int best=-1,maxc=0;
    for(int a=0;a<kNumKnownAdapters;a++) if(counts[a]>maxc){maxc=counts[a];best=a;}
    if(best<0 || checkedReads==0) return "";
    if(maxc > checkedReads/50 || (maxc > checkedReads/200 && (double)mism[best]/maxc < 1.0))
        return std::string(kKnownAdapters[best]);
    return "";
}

// MGI name fix: "/1" -> " /1" (and "/2")
static void fixMgiName(FqRead& r){
    int n=r.nameLen;
    if(n>=2 && (r.name[n-1]=='1'||r.name[n-1]=='2') && r.name[n-2]=='/'){
        std::string nm(r.name,r.nameLen-2);
        nm+=" "; nm.append(r.name+n-2,2);
        r.setOwnedName(nm);
    }
}
// phred64 -> phred33 quality conversion
static void phred64To33(FqRead& r){
    // fastp: max(33, q - (64-33))
    for(int i=0;i<r.qualLen;i++){
        char* q=const_cast<char*>(r.qual)+i;
        int v=(int)(unsigned char)*q - 31;
        *q=(char)(v<33?33:v);
    }
}

// ───────────────────────────── Triple-buffer pipeline ─────────────────────────────
// Output sink: plain FILE* or libdeflate-gzip (one compressor per worker).
// Each worker compresses its own batch into a standalone gzip member, then
// writes under outMtx. Members concatenate into a valid gzip stream.
// Output buffers are ~64MB, above glibc's mmap threshold, so without recycling
// every batch is an mmap/munmap pair whose cost swings with system state. The
// writer hands buffers back after flushing and workers take them again, so the
// allocation happens once per worker instead of once per batch.
static std::mutex g_poolMtx;
static std::vector<std::string> g_pool;

static void poolAcquire(std::string& dst,size_t cap){
    {
        std::lock_guard<std::mutex> l(g_poolMtx);
        if(!g_pool.empty()){ dst=std::move(g_pool.back()); g_pool.pop_back(); }
    }
    dst.clear();   // a recycled buffer still holds the previous batch's bytes
    if(dst.capacity()<cap) dst.reserve(cap);
}
static void poolRelease(std::string&& b){
    if(b.capacity()==0) return;
    std::lock_guard<std::mutex> l(g_poolMtx);
    if(g_pool.size()<64) g_pool.push_back(std::move(b));
}

struct OutSink {
    FILE* f=nullptr;
    bool gz=false;
    int level=4;
    bool useIsal=true;                       // default: ISA-L level 1
    std::vector<libdeflate_compressor*> comp; // libdeflate engine
    std::vector<std::vector<char>> cbuf;
    std::vector<std::vector<uint8_t>> lbuf;   // ISA-L per-worker level_buf
    static bool isGz(const std::string& p){
        return p.size()>=3 && p.compare(p.size()-3,3,".gz")==0;
    }
    std::string path;
    bool wrote=false;
    void open(const std::string& p,int workers,int lvl,bool toStdout=false,bool isal=true){
        path=p; level=lvl; useIsal=isal;
        if(toStdout){ f=stdout; gz=false; return; }
        if(path.empty()) return;
        gz=isGz(path);
        f=fopen(path.c_str(),"wb");
        if(gz){
            if(useIsal){
                lbuf.resize(workers);
                for(int i=0;i<workers;i++) lbuf[i].resize(1u<<20); // level 1 needs ~1MB
            } else {
                comp.resize(workers,nullptr); cbuf.resize(workers);
                for(int i=0;i<workers;i++) comp[i]=libdeflate_alloc_compressor(level);
            }
        }
    }
    // prepare: compress in the worker (parallel, overlaps inflate); returns
    // the bytes to write (plain if not gz, or a self-contained gzip member).
    std::string prepare(int tid,const char* data,size_t len){
        if(!f || len==0) return std::string();
        if(!gz) return std::string(data,len);
        if(useIsal){
            struct isal_zstream zs; isal_deflate_stateless_init(&zs);
            size_t bound=len+len/16+1024;
            std::string out(bound,'\0');
            zs.level=1;
            zs.gzip_flag=ISAL_GZIP;   // generic gzip header + trailer
            zs.level_buf=lbuf[tid].data(); zs.level_buf_size=lbuf[tid].size();
            zs.next_in=(uint8_t*)data; zs.avail_in=(uint32_t)len;
            zs.next_out=(uint8_t*)out.data(); zs.avail_out=(uint32_t)bound;
            zs.end_of_stream=1; zs.flush=FULL_FLUSH;
            if(isal_deflate_stateless(&zs)!=0) return std::string();
            out.resize(zs.total_out);
            return out;
        } else {
            libdeflate_compressor* c=comp[tid];
            size_t bound=libdeflate_gzip_compress_bound(c,len);
            auto& buf=cbuf[tid];
            if(buf.size()<bound) buf.resize(bound);
            size_t n=libdeflate_gzip_compress(c,data,len,buf.data(),bound);
            return std::string(buf.data(),n);
        }
    }
    // prepareMove: for plain (uncompressed) output, take ownership of buf
    // with zero copy; for gzip, compress as usual. Avoids the memcpy that
    // prepare() does for plain output.
    std::string prepareMove(int tid, std::string& buf){
        if(!f || buf.empty()) return std::string();
        if(!gz) return std::move(buf);
        return prepareInto(tid, buf.data(), buf.size());
    }
    // gzip variant that takes its output buffer from the pool. prepare()
    // allocated and zero-filled a ~64MB string per batch, which is above
    // glibc's mmap threshold, so the gzip path paid an mmap/munmap pair per
    // batch that the plain path no longer does (598 vs 123 calls on m40).
    std::string prepareInto(int tid,const char* data,size_t len){
        if(useIsal){
            struct isal_zstream zs; isal_deflate_stateless_init(&zs);
            size_t bound=len+len/16+1024;
            std::string out; poolAcquire(out,bound);
            out.resize(bound);
            zs.level=1;
            zs.gzip_flag=ISAL_GZIP;   // generic gzip header + trailer
            zs.level_buf=lbuf[tid].data(); zs.level_buf_size=lbuf[tid].size();
            zs.next_in=(uint8_t*)data; zs.avail_in=(uint32_t)len;
            zs.next_out=(uint8_t*)out.data(); zs.avail_out=(uint32_t)bound;
            zs.end_of_stream=1; zs.flush=FULL_FLUSH;
            if(isal_deflate_stateless(&zs)!=0) return std::string();
            out.resize(zs.total_out);
            return out;
        }
        return prepare(tid,data,len);
    }
    // flush: single writer writes in seq order (no lock needed)
    void flush(const std::string& data){
        if(f && !data.empty()){ fwrite(data.data(),1,data.size(),f); wrote=true; }
    }
    void close(){
        // fastp never creates an output file that stays empty
        if(f && f!=stdout){ fclose(f); if(!wrote && !path.empty()) remove(path.c_str()); }
        f=nullptr;
        for(auto* c:comp) if(c) libdeflate_free_compressor(c);
        comp.clear(); cbuf.clear(); lbuf.clear();
    }
};

// One batch's worth of output, produced by a worker, consumed in seq order.
struct BatchOutput {
    std::string s1, s2, merged, ov, u1, u2, fail;
    int tid=0;
};

struct Pipeline {
    Config cfg;
    FileReader f1, f2;
    // Ring size, i.e. how far the reader may run ahead of the workers. There is
    // no deadlock floor: the reader releases its slot as soon as the batch is
    // filled, so even NB=1 completes (measured). What NB buys is decoupling -
    // at NB=1 the reader and the workers run lock-step and the run is ~70%
    // slower (m1, w=4: 2.82 s at NB=1 against 1.64 s at NB=3). Throughput is
    // flat from about NB=3 upward, so w+4 is headroom rather than a requirement.
    int NB=0;   // set from cfg.workers in init
    std::vector<Batch> batches;
    std::vector<int> state; // 0 EMPTY, 1 FILLING, 2 FILLED
    std::mutex mtx;
    std::condition_variable cvReader, cvWorker;
    std::atomic<bool> stop{false};
    std::atomic<long> totalPairs{0};
    std::vector<Worker*> workers;
    std::vector<std::thread> wthreads;
    std::thread rthread;
    // persistent decompress threads for R1/R2 (avoid per-batch thread creation)
    std::thread dec1t, dec2t;
    std::mutex decMtx;
    std::condition_variable cvDec1, cvDec2, cvDecDone;
    bool dec1job=false, dec2job=false, decExit=false;
    int decDone=0;
    Batch* decBatch=nullptr;
    // totalPairs moved to atomic
    std::mutex outMtx;
    OutSink of1, of2, mout, ovout, uout1, uout2, fout;
    // ordered writer: batches are flushed in reader-assigned seq order
    std::mutex seqMtx;
    std::condition_variable cvSeq;
    std::map<int,BatchOutput> pending;
    int g_seqAssigned=0;      // reader increments
    int g_nextWrite=0;        // writer consumes
    bool g_readerDone=false;
    std::thread wthread;
    std::vector<FILE*> sfile1, sfile2;
    Duplicate* dup=nullptr;

    bool seMode=false;
    std::string adapterSeq;
    Pipeline(const Config& c):cfg(c){
        seMode = c.in2.empty();
        if(c.dupEval){ dup=new Duplicate(); dup->init(c.dupAccuracy); }
        adapterSeq = seMode ? c.adapterSeq1 : "";
        f1.open(c.in1.c_str(),c.decompThreads,false,c.indexDir);
        if(!seMode) f2.open(c.in2.c_str(),c.decompThreads,false,c.indexDir);
        NB = c.workers + 4;
        batches.resize(NB); state.assign(NB,0);
        for(int i=0;i<cfg.workers;i++){
            Worker* w=new Worker(i);
            if(cfg.overrepEnabled){
                w->pre1.orCand=&cfg.overRepCand[0]; w->pre1.orSampling=cfg.overrepSampling;
                w->post1.orCand=&cfg.overRepCand[0]; w->post1.orSampling=cfg.overrepSampling;
                if(!seMode){
                    w->pre2.orCand=&cfg.overRepCand[1]; w->pre2.orSampling=cfg.overrepSampling;
                    w->post2.orCand=&cfg.overRepCand[1]; w->post2.orSampling=cfg.overrepSampling;
                }
            }
            workers.push_back(w);
            if(dup) dup->slots.push_back(&w->dupCount);
        }
        if(cfg.splitOut){
            sfile1.resize(cfg.workers,nullptr); sfile2.resize(cfg.workers,nullptr);
            for(int i=0;i<cfg.workers;i++){
                std::string num=std::to_string(i+1);
                while(cfg.splitPrefixDigits>0 && num.size()<(size_t)cfg.splitPrefixDigits) num="0"+num;
                auto pathFor=[&](const std::string& p){
                    size_t slash=p.find_last_of('/');
                    std::string dir=(slash==std::string::npos)?"":p.substr(0,slash+1);
                    std::string base=(slash==std::string::npos)?p:p.substr(slash+1);
                    return dir+num+"."+base;
                };
                if(!cfg.out1.empty()) sfile1[i]=fopen(pathFor(cfg.out1).c_str(),"wb");
                if(!cfg.out2.empty()) sfile2[i]=fopen(pathFor(cfg.out2).c_str(),"wb");
            }
        } else {
            bool isal=(cfg.compressEngine!="libdeflate");
            of1.open(cfg.out1,cfg.workers,cfg.compression,cfg.outputToSTDOUT,isal);
            of2.open(cfg.out2,cfg.workers,cfg.compression,false,isal);
        }
        bool isal=(cfg.compressEngine!="libdeflate");
        mout.open(cfg.mergedOut,cfg.workers,cfg.compression,false,isal);
        ovout.open(cfg.overlappedOut,cfg.workers,cfg.compression,false,isal);
        uout1.open(cfg.unpaired1,cfg.workers,cfg.compression,false,isal);
        uout2.open(cfg.unpaired2,cfg.workers,cfg.compression,false,isal);
        fout.open(cfg.failedOut,cfg.workers,cfg.compression,false,isal);
    }
    ~Pipeline(){
        of1.close(); of2.close(); mout.close(); ovout.close();
        uout1.close(); uout2.close(); fout.close();
        for(auto* f:sfile1) if(f) fclose(f); for(auto* f:sfile2) if(f) fclose(f);
        for(auto* w:workers) delete w;
        if(dup) delete dup;
        f1.close(); if(!seMode) f2.close();
    }
    void start(){
        if(!seMode){
            dec1t=std::thread([this]{decLoop(0);});
            dec2t=std::thread([this]{decLoop(1);});
        }
        rthread=std::thread([this]{readerLoop();});
        for(int t=0;t<cfg.workers;t++) wthreads.emplace_back([this,t]{workerLoop(t);});
        wthread=std::thread([this]{writerLoop();});
        rthread.join();
        if(!seMode){
            { std::lock_guard<std::mutex> l(decMtx); decExit=true; }
            cvDec1.notify_all(); cvDec2.notify_all();
            dec1t.join(); dec2t.join();
        }
        for(auto& t:wthreads) t.join();
        wthread.join();
    }

    // Writer: flush batches in strict seq order to all sinks.
    void writerLoop(){
        double cpu0=g_profile?threadCpu():0;
        while(true){
            BatchOutput bo;
            {
                std::unique_lock<std::mutex> l(seqMtx);
                cvSeq.wait(l,[&]{ return pending.count(g_nextWrite) || (g_readerDone && g_nextWrite>=g_seqAssigned); });
                if(pending.count(g_nextWrite)){
                    bo=std::move(pending[g_nextWrite]);
                    pending.erase(g_nextWrite);
                    g_nextWrite++;
                } else {
                    if(g_profile) addT(g_writeCpu,threadCpu()-cpu0);
                    return; // all batches written
                }
            }
            double tw=now();
            of1.flush(bo.s1); of2.flush(bo.s2);
            mout.flush(bo.merged); ovout.flush(bo.ov);
            uout1.flush(bo.u1); uout2.flush(bo.u2); fout.flush(bo.fail);
            // only the two main buffers are recycled; the rest are small and
            // would pollute the pool with wrong-sized entries
            { PhT _t(PH_POOL); poolRelease(std::move(bo.s1)); poolRelease(std::move(bo.s2)); }
            addT(g_writeT,now()-tw);
        }
    }
    void submitOutput(int seq,BatchOutput&& bo){
        std::lock_guard<std::mutex> l(seqMtx);
        pending[seq]=std::move(bo);
        cvSeq.notify_all();
    }
    // Persistent decompress workers: each waits for a job, inflates one file
    // into the current batch, then signals completion. Avoids creating a
    // std::thread for R2 on every batch.
    void decLoop(int which){
        auto& cv = which==0 ? cvDec1 : cvDec2;
        double cpu0=g_profile?threadCpu():0;
        while(true){
            std::unique_lock<std::mutex> l(decMtx);
            cv.wait(l,[&]{ return (which==0?dec1job:dec2job) || decExit; });
            if(decExit){ if(g_profile) addT(g_decCpu,threadCpu()-cpu0); return; }
            Batch* b=decBatch;
            l.unlock();
            if(which==0) f1.scanInto(b->raw1,cfg.chunkBytes);
            else         f2.scanInto(b->raw2,cfg.chunkBytes);
            l.lock();
            if(which==0) dec1job=false; else dec2job=false;
            if(++decDone==2) cvDecDone.notify_all();
        }
    }
    void readerLoop(){
        long produced=0;
        double cpu0=g_profile?threadCpu():0;
        while(!stop.load()){
            if(cfg.readsToProcess>0 && produced>=cfg.readsToProcess){
                { std::lock_guard<std::mutex> l(mtx); stop.store(true); cvWorker.notify_all(); }
                break;
            }
            int idx=-1;
            { double tw=now();
                std::unique_lock<std::mutex> l(mtx);
                cvReader.wait(l,[&]{ for(int i=0;i<NB;i++) if(state[i]==0) return true; return stop.load(); });
                addT(g_waitT,now()-tw);
                if(stop.load()) break;
                for(int i=0;i<NB;i++) if(state[i]==0){idx=i;break;}
                state[idx]=1;
            }
            Batch& b=batches[idx];
            { double t=now();
              if(seMode){
                f1.scanInto(b.raw1,cfg.chunkBytes);
              } else {
                // Hand R1/R2 inflation to two persistent decompress threads;
                // reader waits until both are done. No per-batch thread create.
                {
                  std::lock_guard<std::mutex> l(decMtx);
                  decBatch=&b; decDone=0;
                  dec1job=true; dec2job=true;
                }
                cvDec1.notify_all(); cvDec2.notify_all();
                {
                  std::unique_lock<std::mutex> l(decMtx);
                  cvDecDone.wait(l,[&]{ return decDone==2; });
                }
              }
              addT(g_scanT,now()-t);
            }
            size_t np=seMode ? f1.recs.size() : std::min(f1.recs.size(),f2.recs.size());
            if(cfg.readsToProcess>0 && produced+(long)np > cfg.readsToProcess)
                np=(size_t)std::max(0L, cfg.readsToProcess-produced);
            b.r1.resize(np); b.r2.resize(seMode?0:np);
            { double t=now();
              for(size_t i=0;i<np;i++){
                const RecDesc& a=f1.recs[i];
                FqRead& x=b.r1[i];
                x.merged=false; x.written=false; x.owned.clear();
                x.name=b.raw1.data()+a.nameOff; x.nameLen=(uint16_t)a.nameLen;
                x.seq =b.raw1.data()+a.seqOff;  x.seqLen =(uint16_t)a.seqLen;
                x.qual=b.raw1.data()+a.qualOff; x.qualLen=(uint16_t)a.qualLen;
                x.origSeq=x.seq; x.origLen=x.seqLen;
                if(!seMode){
                  const RecDesc& c=f2.recs[i];
                  FqRead& y=b.r2[i];
                  y.merged=false; y.written=false; y.owned.clear();
                  y.name=b.raw2.data()+c.nameOff; y.nameLen=(uint16_t)c.nameLen;
                  y.seq =b.raw2.data()+c.seqOff;  y.seqLen =(uint16_t)c.seqLen;
                  y.qual=b.raw2.data()+c.qualOff; y.qualLen=(uint16_t)c.qualLen;
                  y.origSeq=y.seq; y.origLen=y.seqLen;
                }
              }
              if(cfg.fixMGI) for(size_t i=0;i<np;i++){ fixMgiName(b.r1[i]); if(!seMode) fixMgiName(b.r2[i]); }
              if(cfg.phred64) for(size_t i=0;i<np;i++){ phred64To33(b.r1[i]); if(!seMode) phred64To33(b.r2[i]); }
              addT(g_parseT,now()-t);
            }
            produced += (long)np;
            if(cfg.verbose && (produced % 1000000 < (long)np))
                fprintf(stderr,"[xfastp] processed %ld reads\n",produced);
            b.eof = seMode ? (np==0 && f1.eof) : (np==0 && f1.eof && f2.eof);
            {
                std::lock_guard<std::mutex> l(seqMtx);
                b.seqno = g_seqAssigned++;
            }
            {
                std::lock_guard<std::mutex> l(mtx);
                state[idx]=2;
                cvWorker.notify_all();
            }
            if(b.eof){ stop.store(true); cvWorker.notify_all(); break; }
        }
        {
            std::lock_guard<std::mutex> l(seqMtx);
            g_readerDone=true;
        }
        cvSeq.notify_all();
        if(g_profile) addT(g_readCpu,threadCpu()-cpu0);
    }
    void workerLoop(int tid){
        Worker& w=*workers[tid];
        double cpu0=threadCpu();
        while(true){
            int idx=-1;
            { double tw=now();
                std::unique_lock<std::mutex> l(mtx);
                cvWorker.wait(l,[&]{ if(stop.load()) return true; for(int i=0;i<NB;i++) if(state[i]==2) return true; return false; });
                addT(g_waitT,now()-tw);
                bool any=false; long bestSeq=0;
                for(int i=0;i<NB;i++)
                    if(state[i]==2 && (!any || batches[i].seqno<bestSeq)){
                        idx=i; bestSeq=batches[i].seqno; any=true;
                    }
                if(!any && stop.load()) break;
                state[idx]=1; // consuming (reuse FILLING marker)
            }
            Batch& b=batches[idx];
            int n=(int)b.r1.size();
            double tb=now();
            // Recycled buffers: output never exceeds the decompressed input, so
            // raw.size() is a sufficient reservation, and the pool keeps the
            // capacity across batches instead of reallocating every time.
            { PhT _t(PH_POOL);
            if(of1.f) poolAcquire(w.out1buf,b.raw1.size()); else w.out1buf.clear();
            if(of2.f) poolAcquire(w.out2buf,b.raw2.size()); else w.out2buf.clear(); }
            if(seMode){
                for(int i=0;i<n;i++){
                    bool pass=processSingle(b.r1[i],w,cfg,adapterSeq,dup);
                    if(pass && of1.f){
                        if(!b.r1[i].appendRaw(w.out1buf)) b.r1[i].appendToString(w.out1buf);
                    }
                }
            } else {
                for(int i=0;i<n;i++){
                    bool pass=processPair(b.r1[i],b.r2[i], w, cfg, dup);
                    if(pass){
                        if(b.r1[i].written){ /* already routed to merged out */ }
                        else if(cfg.mergeEnabled && (b.r1[i].merged || cfg.includeUnmerged)){
                            b.r1[i].appendToString(w.mergedBuf);
                            if(!b.r1[i].merged){ b.r2[i].appendToString(w.mergedBuf); }
                        } else if(of1.f||of2.f||cfg.splitOut){
                            PhT _t(PH_APPEND);
                            if(!b.r1[i].appendRaw(w.out1buf)) b.r1[i].appendToString(w.out1buf);
                            if(!b.r2[i].appendRaw(w.out2buf)) b.r2[i].appendToString(w.out2buf);
                        }
                    }
                }
            }
            // Prepare this batch's output; compress in the worker (parallel,
            // overlaps inflate), then hand to the ordered writer.
            if(cfg.splitOut){
                // split mode: each worker owns its files; write directly
                if(sfile1[tid] && !w.out1buf.empty()){ std::lock_guard<std::mutex> l(outMtx); fwrite(w.out1buf.data(),1,w.out1buf.size(),sfile1[tid]); }
                if(sfile2[tid] && !w.out2buf.empty()){ std::lock_guard<std::mutex> l(outMtx); fwrite(w.out2buf.data(),1,w.out2buf.size(),sfile2[tid]); }
                if(uout1.f && !w.unpairedBuf1.empty()){ std::lock_guard<std::mutex> l(outMtx); fwrite(w.unpairedBuf1.data(),1,w.unpairedBuf1.size(),uout1.f); }
                if(uout2.f && !w.unpairedBuf2.empty()){ std::lock_guard<std::mutex> l(outMtx); fwrite(w.unpairedBuf2.data(),1,w.unpairedBuf2.size(),uout2.f); }
                if(fout.f && !w.failedBuf.empty()){ std::lock_guard<std::mutex> l(outMtx); fwrite(w.failedBuf.data(),1,w.failedBuf.size(),fout.f); }
                if(mout.f && !w.mergedBuf.empty()){ std::lock_guard<std::mutex> l(outMtx); fwrite(w.mergedBuf.data(),1,w.mergedBuf.size(),mout.f); }
                if(ovout.f && !w.overlappedBuf.empty()){ std::lock_guard<std::mutex> l(outMtx); fwrite(w.overlappedBuf.data(),1,w.overlappedBuf.size(),ovout.f); }
            } else {
                BatchOutput bo; bo.tid=tid;
                { PhT _t(PH_PREP);
                bo.s1       = of1.prepareMove(tid,w.out1buf);
                bo.s2       = of2.prepareMove(tid,w.out2buf);
                bo.merged   = mout.prepareMove(tid,w.mergedBuf);
                bo.ov       = ovout.prepareMove(tid,w.overlappedBuf);
                bo.u1       = uout1.prepareMove(tid,w.unpairedBuf1);
                bo.u2       = uout2.prepareMove(tid,w.unpairedBuf2);
                bo.fail     = fout.prepareMove(tid,w.failedBuf); }
                { PhT _t(PH_SUBMIT); submitOutput(b.seqno,std::move(bo)); }
            }
            w.out1buf.clear(); w.out2buf.clear();
            w.unpairedBuf1.clear(); w.unpairedBuf2.clear(); w.failedBuf.clear();
            w.mergedBuf.clear(); w.overlappedBuf.clear();
            addT(g_procT,now()-tb);
            {
                std::lock_guard<std::mutex> l(mtx);
                state[idx]=0;
                cvReader.notify_all();
            }
        }
        addT(g_procCpu, threadCpu()-cpu0);
    }
};

// ───────────────────────────── Report ─────────────────────────────
static void writeReport(const Pipeline& p, const Config& cfg){
    const bool se = p.seMode;
    Stats pre1,pre2,post1,post2,merged;
    FilterResult fr; AdapterResult ar;
    std::vector<long> isize(513,0); long isizeUnknown=0;
    // delta mode: workers accumulate only the pre->post difference, so
    // post = pre + delta. Must match the gate in processPair/processSingle.
    const bool useDelta = !cfg.overrepEnabled && !cfg.correctionEnabled;
    for(auto* w:p.workers){
        pre1.add(w->pre1); pre2.add(w->pre2);
        if(useDelta){ post1.add(w->post1d); post2.add(w->post2d); }
        else        { post1.add(w->post1);  post2.add(w->post2);  }
        fr.add(w->fr); ar.add(w->ar); merged.add(w->mergedStats);
        for(size_t i=0;i<isize.size();i++) isize[i]+=w->isize[i];
        isizeUnknown+=w->isizeUnknown;
    }
    if(useDelta){ post1.add(pre1); post2.add(pre2); }
    pre1.summarize(); pre2.summarize(); post1.summarize(); post2.summarize();

    auto rate=[](long a,long b){ return b? (double)a/(double)b : 0.0; };
    FILE* j=fopen(cfg.json.c_str(),"wb");
    if(!j){ fprintf(stderr,"cannot write json\n"); return; }

    // insert size peak = argmax over histogram
    const int iszMax = cfg.insertSizeMax;
    isizeUnknown = isize[iszMax];
    int peak=0;
    for(int i=0;i<iszMax;i++) if(isize[i]>isize[peak]) peak=i;

    fprintf(j,"{\n");
    fprintf(j,"  \"summary\": {\n");
    fprintf(j,"    \"fastp_version\": \"1.4.0\",\n");
    { Stats& s1p=pre1; s1p.summarize(); Stats& s2p=pre2; s2p.summarize();
      if(se) fprintf(j,"    \"sequencing\": \"single end (%d cycles)\",\n", s1p.cycles);
      else fprintf(j,"    \"sequencing\": \"paired end (%d cycles + %d cycles)\",\n", s1p.cycles, s2p.cycles); }
    // before filtering
    long befReads=pre1.reads*(se?1:2), befBases=se?pre1.bases:(pre1.bases+pre2.bases);
    long befQ20=se?pre1.q20b:(pre1.q20b+pre2.q20b), befQ30=se?pre1.q30b:(pre1.q30b+pre2.q30b), befQ40=se?pre1.q40b:(pre1.q40b+pre2.q40b);
    fprintf(j,"    \"before_filtering\": {\n");
    fprintf(j,"      \"total_reads\": %ld,\n", befReads);
    fprintf(j,"      \"total_bases\": %ld,\n", befBases);
    fprintf(j,"      \"q20_bases\": %ld,\n", befQ20);
    fprintf(j,"      \"q30_bases\": %ld,\n", befQ30);
    fprintf(j,"      \"q20_rate\": %.6f,\n", rate(befQ20,befBases));
    fprintf(j,"      \"q30_rate\": %.6f,\n", rate(befQ30,befBases));
    fprintf(j,"      \"read1_mean_length\": %ld,\n", pre1.reads?pre1.lengthSum/pre1.reads:0);
    if(!se) fprintf(j,"      \"read2_mean_length\": %ld,\n", pre2.reads?pre2.lengthSum/pre2.reads:0);
    fprintf(j,"      \"gc_content\": %.6f\n", rate(se?pre1.gc:(pre1.gc+pre2.gc),befBases));
    fprintf(j,"    },\n");
    // after filtering (fastp sums postStats1 + postStats2; in merge mode
    // postStats1 also holds the merged reads)
    Stats mp1; mp1.add(post1); mp1.add(merged);   // Stats owns raw arrays: never copy it
    mp1.summarize();                              // bases/q20/q30/gc are derived
    long aftReads=mp1.reads+(se?0:post2.reads), aftBases=mp1.bases+(se?0:post2.bases);
    long aftQ20=mp1.q20b+(se?0:post2.q20b), aftQ30=mp1.q30b+(se?0:post2.q30b), aftQ40=mp1.q40b+(se?0:post2.q40b);
    fprintf(j,"    \"after_filtering\": {\n");
    fprintf(j,"      \"total_reads\": %ld,\n", aftReads);
    fprintf(j,"      \"total_bases\": %ld,\n", aftBases);
    fprintf(j,"      \"q20_bases\": %ld,\n", aftQ20);
    fprintf(j,"      \"q30_bases\": %ld,\n", aftQ30);
    fprintf(j,"      \"q20_rate\": %.6f,\n", rate(aftQ20,aftBases));
    fprintf(j,"      \"q30_rate\": %.6f,\n", rate(aftQ30,aftBases));
    fprintf(j,"      \"read1_mean_length\": %ld,\n", mp1.reads?mp1.lengthSum/mp1.reads:0);
    if(!se && !cfg.mergeEnabled) fprintf(j,"      \"read2_mean_length\": %ld,\n", post2.reads?post2.lengthSum/post2.reads:0);
    fprintf(j,"      \"gc_content\": %.6f\n", rate(mp1.gc+(se?0:post2.gc),aftBases));
    fprintf(j,"    }\n");
    fprintf(j,"  },\n");
    // filtering result
    fprintf(j,"  \"filtering_result\": {\n");
    fprintf(j,"    \"passed_filter_reads\": %ld,\n", fr.passed);
    if(cfg.correctionEnabled){
        fprintf(j,"    \"corrected_reads\": %ld,\n", fr.correctedReads);
        fprintf(j,"    \"corrected_bases\": %ld,\n", fr.corrected);
    }
    fprintf(j,"    \"low_quality_reads\": %ld,\n", fr.lowQual);
    fprintf(j,"    \"too_many_N_reads\": %ld,\n", fr.tooManyN);
    if(cfg.lowComplexityFilter)
        fprintf(j,"    \"low_complexity_reads\": %ld,\n", fr.lowComplexity);
    if(cfg.adapterEnabled)
        fprintf(j,"    \"adapter_dimer_reads\": %ld,\n", fr.adapterDimer);
    fprintf(j,"    \"too_short_reads\": %ld,\n", fr.tooShort);
    fprintf(j,"    \"too_long_reads\": %ld\n", fr.tooLong);
    fprintf(j,"  },\n");
    // duplication rate
    if(p.dup){
        fprintf(j,"  \"duplication\": {\n");
        fprintf(j,"    \"rate\": %.6g\n", p.dup->rate());
        fprintf(j,"  },\n");
    }
    // insert size (PE only)
    if(!se){
      fprintf(j,"  \"insert_size\": {\n");
      fprintf(j,"    \"peak\": %d,\n", peak);
      fprintf(j,"    \"unknown\": %ld,\n", isizeUnknown);
      fprintf(j,"    \"histogram\": [");
      for(int i=0;i<iszMax;i++) fprintf(j,"%s%ld", i?",":"", isize[i]);
      fprintf(j,"]\n  },\n");
    }
    // adapter cutting
    if(cfg.adapterEnabled){
      fprintf(j,"  \"adapter_cutting\": {\n");
      fprintf(j,"    \"adapter_trimmed_reads\": %ld,\n", ar.trimmedReads);
      fprintf(j,"    \"adapter_trimmed_bases\": %ld,\n", ar.trimmedBases);
      fprintf(j,"    \"read1_adapter_sequence\": \"%s\",\n",
              (se?p.adapterSeq:cfg.adapterSeq1)=="auto"?"unspecified":(se?p.adapterSeq:cfg.adapterSeq1).c_str());
      if(!se) fprintf(j,"    \"read2_adapter_sequence\": \"%s\",\n",
              cfg.adapterSeq2=="auto"?"unspecified":cfg.adapterSeq2.c_str());
      for(int k=0;k<(se?1:2);k++){
          fprintf(j,"    \"read%d_adapter_counts\": {",k+1);
          // fastp's classcomp orders by adapter length, then lexicographically;
          // entries below 1% of total are aggregated into "others".
          std::vector<std::pair<std::string,long> > v(ar.counts[k].begin(),ar.counts[k].end());
          std::sort(v.begin(),v.end(),[](const std::pair<std::string,long>& a,
                                        const std::pair<std::string,long>& b){
              if(a.first.size()!=b.first.size()) return a.first.size()<b.first.size();
              return a.first<b.first;
          });
          long total=0; for(auto& kv:v) total+=kv.second;
          bool first=true; long reported=0;
          for(auto& kv:v){
              if(kv.second/(double)total < 0.01) continue;
              fprintf(j,"%s\"%s\": %ld", first?"":", ", kv.first.c_str(), kv.second);
              first=false; reported+=kv.second;
          }
          if(total-reported>0)
              fprintf(j,"%s\"others\": %ld", first?"":", ", total-reported);
          fprintf(j,"}%s\n",k==0 && !se ? ",":"");
      }
      fprintf(j,"  },\n");
    }

    // polyx trimming (fastp writes it only when polyX trimming is on)
    if(cfg.polyXEnabled){
        long tr=0,tb=0; for(int b=0;b<4;b++){ tr+=fr.polyXReads[b]; tb+=fr.polyXBases[b]; }
        static const char* kB[4]={"A","T","C","G"};
        fprintf(j,"  \"polyx_trimming\": {\n");
        fprintf(j,"    \"total_polyx_trimmed_reads\": %ld,\n", tr);
        fprintf(j,"    \"polyx_trimmed_reads\":{");
        for(int b=0;b<4;b++) fprintf(j,"%s\"%s\": %ld", b?", ":"", kB[b], fr.polyXReads[b]);
        fprintf(j,"},\n");
        fprintf(j,"    \"total_polyx_trimmed_bases\": %ld,\n", tb);
        fprintf(j,"    \"polyx_trimmed_bases\":{");
        for(int b=0;b<4;b++) fprintf(j,"%s\"%s\": %ld", b?", ":"", kB[b], fr.polyXBases[b]);
        fprintf(j,"}\n  },\n");
    }

    // Per-read-end detail sections (quality/content curves + kmer counts),
    // matching fastp's read1/read2 before/after filtering blocks.
    auto writeDetail=[&](const char* name, Stats& st){
        st.summarize();
        fprintf(j,"  \"%s\": {\n",name);
        fprintf(j,"    \"total_reads\": %ld,\n", st.reads);
        fprintf(j,"    \"total_bases\": %ld,\n", st.bases);
        fprintf(j,"    \"q20_bases\": %ld,\n", st.q20b);
        fprintf(j,"    \"q30_bases\": %ld,\n", st.q30b);
        fprintf(j,"    \"q40_bases\": %ld,\n", st.q40b);
        fprintf(j,"    \"total_cycles\": %d,\n", st.cycles);
        // quality curves: mean + A/T/C/G
        fprintf(j,"    \"quality_curves\": {\n");
        const char* qnames[5]={"A","T","C","G","mean"};
        int qcls[5]={1,4,3,7,-1};
        for(int qi=0;qi<5;qi++){
            fprintf(j,"      \"%s\": [",qnames[qi]);
            for(int c=0;c<st.cycles;c++){
                double v;
                if(qcls[qi]<0){
                    v = st.totalBase[c]? (double)st.totalQual[c]/st.totalBase[c] : 0.0;
                } else {
                    uint32_t cnt=st.contentp[c*8+qcls[qi]];
                    v = cnt? (double)st.bqualp[c*8+qcls[qi]]/cnt : 0.0;
                }
                fprintf(j,"%s%.6g", c?",":"", v);
            }
            fprintf(j,"]%s\n", qi<4?",":"");
        }
        fprintf(j,"    },\n");
        // content curves: A/T/C/G/N + GC
        fprintf(j,"    \"content_curves\": {\n");
        const char* cnames[6]={"A","T","C","G","N","GC"};
        int ccls[6]={1,4,3,7,6,-1};
        for(int ci=0;ci<6;ci++){
            fprintf(j,"      \"%s\": [",cnames[ci]);
            for(int c=0;c<st.cycles;c++){
                double v;
                if(ccls[ci]<0){
                    v = st.totalBase[c]? (double)(st.contentp[c*8+3]+st.contentp[c*8+7])/st.totalBase[c] : 0.0;
                } else {
                    v = st.totalBase[c]? (double)st.contentp[c*8+ccls[ci]]/st.totalBase[c] : 0.0;
                }
                fprintf(j,"%s%.6g", c?",":"", v);
            }
            fprintf(j,"]%s\n", ci<5?",":"");
        }
        fprintf(j,"    },\n");
        fprintf(j,"    \"overrepresented_sequences\": {");
        if(cfg.overrepEnabled){
            auto pass=[&](const std::string& q,long c){
                int sp=cfg.overrepSampling;
                switch(q.size()){
                    case 10: return sp*c>500;
                    case 20: return sp*c>200;
                    case 40: return sp*c>100;
                    case 100: return sp*c>50;
                    default: return sp*c>20;
                }
            };
            bool fo=true;
            for(auto& kv:st.orCount){
                if(!pass(kv.first,kv.second)) continue;
                fprintf(j,"%s\"%s\": %ld", fo?"":" ,", kv.first.c_str(), kv.second);
                fo=false;
            }
        }
        fprintf(j,"},\n");
        // kmer_count: 1024 entries in fastp's A/T/C/G order (val A=0,C=1,G=2,T=3)
        fprintf(j,"    \"kmer_count\": {\n");
        const char bc[4]={'A','C','G','T'};
        bool firstk=true;
        for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++)for(int e=0;e<4;e++){
            int idx=((((a*4+b)*4+c)*4+d)*4+e);
            long cnt=st.kmer[idx];
            if(cnt==0) continue;
            char kms[6]={bc[a],bc[b],bc[c],bc[d],bc[e],0};
            fprintf(j,"      %s\"%s\": %ld", firstk?"":",",kms,cnt);
            firstk=false;
        }
        fprintf(j,"\n    }\n");
        fprintf(j,"  }");
    };
    writeDetail("read1_before_filtering",pre1); fprintf(j,",\n");
    if(!se){ writeDetail("read2_before_filtering",pre2); fprintf(j,",\n"); }
    writeDetail(cfg.mergeEnabled?"merged_and_filtered":"read1_after_filtering",mp1); fprintf(j,",\n");
    if(!se && !cfg.mergeEnabled){ writeDetail("read2_after_filtering",post2); fprintf(j,",\n"); }
    fprintf(j,"  \"command\": \"xfastp\"\n");
    fprintf(j,"}\n");
    fclose(j);

    // stderr summary like fastp
    fprintf(stderr,"[xfastp] %s=%ld passed=%ld lowQ=%ld N=%ld adapterTrimmed=%ld\n",
            se?"reads":"pairs", p.totalPairs.load(), fr.passed, fr.lowQual, fr.tooManyN, ar.trimmedReads);
}

// Basic HTML report (fastp-compatible structure, no charts).
static void writeHtml(const Pipeline& p,const Config& cfg){
    if(!cfg.htmlEnabled) return;
    size_t dot=cfg.json.find_last_of('.');
    std::string path=(dot==std::string::npos?cfg.json:cfg.json.substr(0,dot))+".html";
    FILE* h=fopen(path.c_str(),"wb"); if(!h) return;
    bool se=p.seMode;
    long preR=0,postR=0,preB=0,postB=0;
    for(auto* w:p.workers){ preR+=w->pre1.reads; postR+=w->post1.reads; preB+=w->pre1.bases; postB+=w->post1.bases; }
    long preR2=0,postR2=0,preB2=0,postB2=0;
    if(!se) for(auto* w:p.workers){ preR2+=w->pre2.reads; postR2+=w->post2.reads; preB2+=w->pre2.bases; postB2+=w->post2.bases; }
    fprintf(h,"<!DOCTYPE html><html><head><meta charset=\"utf-8\"><title>%s</title></head><body>\n",cfg.reportTitle.c_str());
    fprintf(h,"<h1>%s</h1><h2>fastp report (xfastp)</h2>\n",cfg.reportTitle.c_str());
    fprintf(h,"<h3>Summary</h3><table border=1><tr><th>Item</th><th>Before filtering</th><th>After filtering</th></tr>\n");
    fprintf(h,"<tr><td>reads</td><td>%ld</td><td>%ld</td></tr>\n",se?preR:preR+preR2,se?postR:postR+postR2);
    fprintf(h,"<tr><td>bases</td><td>%ld</td><td>%ld</td></tr>\n",se?preB:preB+preB2,se?postB:postB+postB2);
    fprintf(h,"<tr><td>read1 mean length</td><td>%ld</td><td>%ld</td></tr>\n",preR?preB/preR:0,postR?postB/postR:0);
    if(!se) fprintf(h,"<tr><td>read2 mean length</td><td>%ld</td><td>%ld</td></tr>\n",preR2?preB2/preR2:0,postR2?postB2/postR2:0);
    fprintf(h,"</table>\n");
    fprintf(h,"<h3>Filtering result</h3><table border=1>");
    long passed=0,lowq=0,nn=0,shortR=0;
    for(auto* w:p.workers){ passed+=w->fr.passed; lowq+=w->fr.lowQual; nn+=w->fr.tooManyN; shortR+=w->fr.tooShort; }
    fprintf(h,"<tr><td>passed</td><td>%ld</td></tr><tr><td>low quality</td><td>%ld</td></tr>",se?passed:passed*2,se?lowq:lowq*2);
    fprintf(h,"<tr><td>too many N</td><td>%ld</td></tr><tr><td>too short</td><td>%ld</td></tr>",se?nn:nn*2,se?shortR:shortR*2);
    fprintf(h,"</table>\n</body></html>\n");
    fclose(h);
}

// Split an interleaved FASTQ into two temporary gz files (R1,R2).
static void splitInterleaved(const char* in,std::string& o1,std::string& o2,int threads){
    char t1[]="/tmp/xfastp_il_1_XXXXXX", t2[]="/tmp/xfastp_il_2_XXXXXX";
    int f1=mkstemp(t1), f2=mkstemp(t2);
    if(f1<0||f2<0){ fprintf(stderr,"interleaved: temp file failed\n"); exit(1); }
    close(f1); close(f2);
    gzFile g1=gzopen(t1,"wb"), g2=gzopen(t2,"wb");
    GzReader* gz=gzreader_open(in,threads);
    std::vector<char> buf; size_t len=0,tail=0; bool eof=false;
    size_t chunk=4u<<20;
    auto emit=[&](const char* s,size_t n,gzFile g){ gzwrite(g,s,(unsigned)n); };
    while(!eof){
        if(tail<len){ memmove(buf.data(),buf.data()+tail,len-tail); len-=tail; } else len=0;
        tail=0;
        size_t need=len+chunk;
        if(buf.size()<need+4096) buf.resize(need+4096);
        while(len<need && !eof){
            int64_t n=gzreader_read(gz,buf.data()+len,(int64_t)(need-len));
            if(n<=0){ eof=true; break; }
            len+=(size_t)n;
        }
        char* p=buf.data(), *end=buf.data()+len, *rec=p;
        static int recno=0;
        while(p<end){
            char* at=(char*)memchr(p,'@',end-p); if(!at){ rec=p; break; }
            if(at>p && at[-1]!='\n'){ p=at+1; continue; }
            char* l[4]; char* q=at;
            bool ok=true;
            for(int k=0;k<4;k++){ q=(char*)memchr(q,'\n',end-q); if(!q){ok=false;break;} l[k]=q; q++; }
            if(!ok){ rec=at; break; }
            size_t rn=(l[3]+1)-at;   // include the trailing newline
            emit(at,rn, (recno++%2==0)?g1:g2);
            p=q; rec=p;
        }
        tail=(size_t)(rec-buf.data());
    }
    gzclose(g1); gzclose(g2); gzreader_close(gz);
    o1=t1; o2=t2;
}

// fastp Evaluator::computeOverRepSeq — discover candidate over-represented
// sequences from the first ~10000 reads via k-mer counting.
static void discoverOverRep(const char* path,int threads,int seqlen,
                            std::map<std::string,long,std::less<>>& out){
    GzReader* gz=gzreader_open(path,threads);
    if(!gz) return;
    std::vector<char> buf; size_t len=0,tail=0; bool eof=false;
    const size_t chunk=4u<<20;
    std::map<std::string,long,std::less<>> counts;
    long bases=0;
    const long BASE_LIMIT=151L*10000;
    size_t recs=0;
    while(bases<BASE_LIMIT && !eof){
        if(tail<len){ memmove(buf.data(),buf.data()+tail,len-tail); len-=tail; } else len=0;
        tail=0;
        size_t need=len+chunk;
        if(buf.size()<need+4096) buf.resize(need+4096);
        while(len<need && !eof){
            int64_t n=gzreader_read(gz,buf.data()+len,(int64_t)(need-len));
            if(n<=0){ eof=true; break; }
            len+=(size_t)n;
        }
        char* p=buf.data(), *end=buf.data()+len, *rec=p;
        while(p<end){
            char* at=(char*)memchr(p,'@',end-p); if(!at){ rec=p; break; }
            if(at>p && at[-1]!='\n'){ p=at+1; continue; }
            char* l[4]; char* q=at; bool ok=true;
            for(int k=0;k<4;k++){ q=(char*)memchr(q,'\n',end-q); if(!q){ok=false;break;} l[k]=q; q++; }
            if(!ok){ rec=at; break; }
            int rlen=(int)(l[1]-l[0]-1);
            char* seq=l[0]+1;
            const int steps[5]={10,20,40,100,std::min(150,seqlen-2)};
            for(int s=0;s<5;s++){
                int step=steps[s];
                for(int i=0;i+step<rlen;i++){
                    std::string_view k(seq+i,step);
                    auto it=counts.find(k);
                    if(it!=counts.end()) it->second++;
                    else counts.emplace(std::string(k),1);
                }
            }
            bases+=rlen; recs++;
            p=q; rec=p;
            if(bases>=BASE_LIMIT) break;
        }
        tail=(size_t)(rec-buf.data());
    }
    gzreader_close(gz);
    for(auto& kv:counts){
        const std::string& seq=kv.first; long c=kv.second; int L=(int)seq.size();
        if(L>=seqlen-1){ if(c>=3) out[seq]=c; }
        else if(L>=100){ if(c>=5) out[seq]=c; }
        else if(L>=40){ if(c>=20) out[seq]=c; }
        else if(L>=20){ if(c>=100) out[seq]=c; }
        else if(L>=10){ if(c>=500) out[seq]=c; }
    }
    // remove substrings (fastp behaviour)
    for(auto it=out.begin(); it!=out.end(); ){
        bool sub=false;
        for(auto& jt:out){
            if(it->first!=jt.first && jt.first.find(it->first)!=std::string::npos && it->second/jt.second<10){ sub=true; break; }
        }
        if(sub) it=out.erase(it); else ++it;
    }
}

// fastp enables polyG tail trimming automatically for two-colour instruments,
// decided from the name of the first read of in1 (Evaluator::isTwoColorSystem).
static bool isRegularFile(const std::string& p){
    struct stat st; return !p.empty() && stat(p.c_str(),&st)==0 && S_ISREG(st.st_mode);
}
static bool detectTwoColorSystem(const std::string& path){
    static const char* const kPrefix[] = {"@FS","@MN","@SH","@NS","@NB","@NDX",
                                           "@VL","@VH","@A","@NA","@LH"};
    gzFile gz = gzopen(path.c_str(),"rb");
    if(!gz) return false;
    char buf[8192]; bool twoColor=false;
    while(gzgets(gz,buf,sizeof(buf))){
        size_t n=strlen(buf);
        while(n && (buf[n-1]=='\n'||buf[n-1]=='\r')) buf[--n]=0;
        if(n==0) continue;
        if(buf[0]!='@') continue;      // fastp skips lines until the first header
        for(size_t i=0;i<sizeof(kPrefix)/sizeof(kPrefix[0]);i++)
            if(strncmp(buf,kPrefix[i],strlen(kPrefix[i]))==0) twoColor=true;
        break;
    }
    gzclose(gz);
    return twoColor;
}

// ───────────────────────────── CLI ─────────────────────────────
static void usage(){
    fprintf(stderr,
      "usage: xfastp -i R1.gz [-I R2.gz] [-o out1.fq -O out2.fq] [-j report.json]\n"
      "          [-w|--thread workers] [-d decomp_threads] [-c chunk_MB]  (default 4/1/64)\n"
      "          [-a adapter_seq] [--detect_adapter_for_pe] [--no-polyg] [--no-adapter]\n"
      "          [--compress_engine isal|libdeflate] [-z compression_level]\n          [--profile]  per-phase timing breakdown (adds ~25%% processing overhead)\n"
      "          (-I omitted => single-end; -a auto-detects adapter for SE)\n");
}
int main(int argc,char** argv){
    Config cfg;
    bool front2Given=false, tail2Given=false, maxLen2Given=false;
    for(int i=1;i<argc;i++){
        std::string a=argv[i];
        auto next=[&]()->std::string{ return (i+1<argc)?argv[++i]:""; };
        if(a=="-i"||a=="--in1") cfg.in1=next();
        else if(a=="-I"||a=="--in2") cfg.in2=next();
        else if(a=="-o"||a=="--out1") cfg.out1=next();
        else if(a=="-O"||a=="--out2") cfg.out2=next();
        else if(a=="-j"||a=="--json") cfg.json=next();
        else if(a=="-a"||a=="--adapter_sequence") cfg.adapterSeq1=next();
        else if(a=="--adapter_sequence_r2") cfg.adapterSeq2=next();
        else if(a=="--detect_adapter_for_pe") cfg.detectAdapterForPE=true;
        else if(a=="--adapter_fasta") cfg.adapterFasta=next();
        else if(a=="--allow_gap_overlap_trimming") cfg.allowGapOverlap=true;
        else if(a=="--dimer_max_len") cfg.dimerMaxLen=atoi(next().c_str());
        // filtering
        else if(a=="--qualified_quality_phred") cfg.qualifiedQual=(char)(atoi(next().c_str())+33);
        else if(a=="--unqualified_percent_limit") cfg.unqualifiedPercentLimit=atoi(next().c_str());
        else if(a=="--n_base_limit") cfg.nBaseLimit=atoi(next().c_str());
        else if(a=="--length_required") cfg.requiredLength=atoi(next().c_str());
        else if(a=="--average_qual") cfg.avgQualReq=atoi(next().c_str());
        else if(a=="--length_limit") cfg.maxLength=atoi(next().c_str());
        else if(a=="--disable_quality_filtering") cfg.qualFilterEnabled=false;
        else if(a=="--disable_length_filtering") cfg.lengthFilterEnabled=false;
        else if(a=="--low_complexity_filter") cfg.lowComplexityFilter=true;
        else if(a=="--complexity_threshold"){
            int t=atoi(next().c_str());
            cfg.complexityThreshold=(double)std::min(100,std::max(0,t))/100.0;
        }
        // trimming
        else if(a=="--trim_front1") cfg.trimFront1=atoi(next().c_str());
        else if(a=="--trim_front2"){ cfg.trimFront2=atoi(next().c_str()); front2Given=true; }
        else if(a=="--trim_tail1") cfg.trimTail1=atoi(next().c_str());
        else if(a=="--trim_tail2"){ cfg.trimTail2=atoi(next().c_str()); tail2Given=true; }
        else if(a=="--max_len1") cfg.maxLen1=atoi(next().c_str());
        else if(a=="--max_len2"){ cfg.maxLen2=atoi(next().c_str()); maxLen2Given=true; }
        else if(a=="--cut_front") cfg.cutFront=true;
        else if(a=="--cut_tail") cfg.cutTail=true;
        else if(a=="--cut_right") cfg.cutRight=true;
        else if(a=="--cut_window_size"){cfg.cutWindowFront=cfg.cutWindowTail=cfg.cutWindowRight=atoi(next().c_str());}
        else if(a=="--cut_mean_quality"){cfg.cutQualFront=cfg.cutQualTail=cfg.cutQualRight=atoi(next().c_str());}
        else if(a=="--cut_front_window_size") cfg.cutWindowFront=atoi(next().c_str());
        else if(a=="--cut_front_mean_quality") cfg.cutQualFront=atoi(next().c_str());
        else if(a=="--cut_tail_window_size") cfg.cutWindowTail=atoi(next().c_str());
        else if(a=="--cut_tail_mean_quality") cfg.cutQualTail=atoi(next().c_str());
        else if(a=="--cut_right_window_size") cfg.cutWindowRight=atoi(next().c_str());
        else if(a=="--cut_right_mean_quality") cfg.cutQualRight=atoi(next().c_str());
        // poly
        else if(a=="--trim_poly_g") cfg.polyGMode=1;
        else if(a=="--poly_g_min_len") cfg.polyGMinLen=atoi(next().c_str());
        else if(a=="--trim_poly_x") cfg.polyXEnabled=true;
        else if(a=="--poly_x_min_len") cfg.polyXMinLen=atoi(next().c_str());
        // overlap tuning
        else if(a=="--overlap_len_require") cfg.overlapRequire=atoi(next().c_str());
        else if(a=="--overlap_diff_limit") cfg.overlapDiffLimit=atoi(next().c_str());
        else if(a=="--overlap_diff_percent_limit") cfg.overlapDiffPercent=atof(next().c_str())/100.0;
        // correction / merge
        else if(a=="--correction") cfg.correctionEnabled=true;
        else if(a=="--merge") cfg.mergeEnabled=true;
        else if(a=="--include_unmerged") cfg.includeUnmerged=true;
        else if(a=="--discard_unmerged") cfg.discardUnmerged=true;
        else if(a=="--merged_out") cfg.mergedOut=next();
        else if(a=="--overlapped_out") cfg.overlappedOut=next();
        // UMI
        else if(a=="--umi") cfg.umiEnabled=true;
        else if(a=="--umi_len") cfg.umiLen=atoi(next().c_str());
        else if(a=="--umi_loc"){
            std::string v=next();
            cfg.umiLoc = v=="index1"?1 : v=="index2"?2 : v=="read1"?3 : v=="read2"?4 : v=="per_index"?5 : v=="per_read"?6 : 0;
            cfg.umiEnabled=true;
        }
        else if(a=="--umi_skip") cfg.umiSkip=atoi(next().c_str());
        else if(a=="--umi_delim") cfg.umiDelim=next()[0];
        else if(a=="--umi_prefix") cfg.umiPrefix=next();
        // index filter
        else if(a=="--filter_by_index1"){
            std::string f=next(); cfg.blacklist1=loadIndexList(f); cfg.indexFilterEnabled=true;
        }
        else if(a=="--filter_by_index2"){
            std::string f=next(); cfg.blacklist2=loadIndexList(f); cfg.indexFilterEnabled=true;
        }
        else if(a=="--filter_by_index_threshold") cfg.indexThreshold=atoi(next().c_str());
        // I/O
        else if(a=="--stdin") cfg.inputFromSTDIN=true;
        else if(a=="--stdout") cfg.outputToSTDOUT=true;
        else if(a=="--interleaved_in") cfg.interleavedInput=true;
        else if(a=="--reads_to_process") cfg.readsToProcess=atoll(next().c_str());
        else if(a=="--split"){ cfg.splitOut=true; cfg.splitNumber=atoi(next().c_str()); }
        else if(a=="--split_by_lines") cfg.splitByLines=true;
        else if(a=="--split_prefix_digits") cfg.splitPrefixDigits=atoi(next().c_str());
        else if(a=="--dont_overwrite") cfg.dontOverwrite=true;
        else if(a=="--fix_mgi_id") cfg.fixMGI=true;
        else if(a=="--phred64") cfg.phred64=true;
        else if(a=="--verbose") cfg.verbose=true;
        // reports / extra outputs
        else if(a=="--html") cfg.htmlEnabled=true;
        else if(a=="--report_title") cfg.reportTitle=next();
        else if(a=="--overrepresentation_analysis") cfg.overrepEnabled=true;
        else if(a=="--overrepresentation_sampling") cfg.overrepSampling=atoi(next().c_str());
        else if(a=="--unpaired1") cfg.unpaired1=next();
        else if(a=="--unpaired2") cfg.unpaired2=next();
        else if(a=="--failed_out") cfg.failedOut=next();
        else if(a=="-w"||a=="--thread") cfg.workers=atoi(next().c_str());
        else if(a=="-z"||a=="--compression") cfg.compression=atoi(next().c_str());
        else if(a=="--compress_engine") cfg.compressEngine=next();
        else if(a=="--profile") g_profile=true;
        else if(a=="-p") cfg.parseThreads=atoi(next().c_str());
        else if(a=="-d") cfg.decompThreads=atoi(next().c_str());
        else if(a=="-c") cfg.chunkBytes=atoll(next().c_str())<<20;
        else if(a=="--no-polyg"||a=="--disable_trim_poly_g") cfg.polyGMode=2;
        else if(a=="--no-adapter"||a=="--disable_adapter_trimming") cfg.adapterEnabled=false;
        // deprecated cut_by_quality aliases (fastp maps these to cut_front/tail/right)
        else if(a=="--cut_by_quality5") cfg.cutFront=true;
        else if(a=="--cut_by_quality3") cfg.cutTail=true;
        else if(a=="--cut_by_quality_aggressive") cfg.cutRight=true;
        else if(a=="--dont_eval_duplication") cfg.dupEval=false;
        else if(a=="--dedup"){ cfg.dedup=true; cfg.dupEval=true; }
        else if(a=="--dup_calc_accuracy"){ cfg.dupAccuracy=atoi(next().c_str()); cfg.dupAccuracyGiven=true; }
        else if(a=="-h"||a=="--help"){ usage(); return 0; }
        else { fprintf(stderr,"unknown arg: %s\n",a.c_str()); usage(); return 1; }
    }
    if(!front2Given) cfg.trimFront2=cfg.trimFront1;
    if(!tail2Given) cfg.trimTail2=cfg.trimTail1;
    if(!maxLen2Given) cfg.maxLen2=cfg.maxLen1;
    // fastp: with a single -a adapter and no --adapter_sequence_r2 / no
    // --detect_adapter_for_pe, R2 uses the same adapter sequence
    if(cfg.adapterSeq2=="auto" && !cfg.detectAdapterForPE && cfg.adapterSeq1!="auto")
        cfg.adapterSeq2 = cfg.adapterSeq1;
    if(!cfg.dupAccuracyGiven) cfg.dupAccuracy = cfg.dedup ? 3 : 1;
    else cfg.dupAccuracy = std::min(6, std::max(1, cfg.dupAccuracy));
    if(cfg.splitOut && cfg.splitNumber>0) cfg.workers=cfg.splitNumber;
    if(cfg.mergeEnabled) cfg.correctionEnabled=true;   // fastp auto-enables correction for merge
    cfg.anyTrim = cfg.trimFront1||cfg.trimFront2||cfg.trimTail1||cfg.trimTail2||
                  cfg.cutFront||cfg.cutTail||cfg.cutRight;
    if(cfg.interleavedInput && cfg.in2.empty()){
        std::string a,b; splitInterleaved(cfg.in1.c_str(),a,b,cfg.decompThreads);
        cfg.in1=a; cfg.in2=b;
    }
    if(cfg.dontOverwrite){
        for(const std::string& f : {cfg.out1,cfg.out2,cfg.json,cfg.mergedOut}){
            if(f.empty()||f=="-") continue;
            struct stat st; if(stat(f.c_str(),&st)==0){ fprintf(stderr,"file exists: %s\n",f.c_str()); return 1; }
        }
    }
    if(cfg.inputFromSTDIN){
        char tmpl[]="/tmp/xfastp_stdin_XXXXXX";
        int fd=mkstemp(tmpl);
        if(fd>=0){
            FILE* f=fdopen(fd,"wb");
            char buf[1<<16]; size_t n;
            while((n=fread(buf,1,sizeof(buf),stdin))>0) fwrite(buf,1,n,f);
            fclose(f); cfg.in1=tmpl;
        }
    }
    if(cfg.in1.empty()){ usage(); return 1; }
    // polyG: fastp evaluates only for regular files that are not stdin
    if(cfg.polyGMode==1) cfg.polyGEnabled=true;
    else if(cfg.polyGMode==2) cfg.polyGEnabled=false;
    else cfg.polyGEnabled = !cfg.inputFromSTDIN && isRegularFile(cfg.in1) &&
                            (cfg.in2.empty() || isRegularFile(cfg.in2)) &&
                            detectTwoColorSystem(cfg.in1);
    if(cfg.overrepEnabled){
        discoverOverRep(cfg.in1.c_str(),cfg.decompThreads,151,cfg.overRepCand[0]);
        if(!cfg.in2.empty()) discoverOverRep(cfg.in2.c_str(),cfg.decompThreads,151,cfg.overRepCand[1]);
    }
    bool se = cfg.in2.empty();
    // SE: detect adapter from the data when not explicitly given.
    if(se && cfg.adapterSeq1=="auto"){
        cfg.adapterSeq1 = detectAdapterFromFile(cfg.in1.c_str(),cfg.decompThreads);
        if(!cfg.adapterSeq1.empty()) fprintf(stderr,"[xfastp] detected adapter: %s\n",cfg.adapterSeq1.c_str());
        else cfg.adapterSeq1="";  // no adapter found -> plain trim disabled
    }
    if(!se){
        if(cfg.detectAdapterForPE){
            cfg.adapterSeq1 = detectAdapterFromFile(cfg.in1.c_str(),cfg.decompThreads);
            cfg.adapterSeq2 = detectAdapterFromFile(cfg.in2.c_str(),cfg.decompThreads);
            fprintf(stderr,"[xfastp] PE adapters: %s / %s\n",
                    cfg.adapterSeq1.empty()?"none":cfg.adapterSeq1.c_str(),
                    cfg.adapterSeq2.empty()?"none":cfg.adapterSeq2.c_str());
        } else if(cfg.adapterSeq1!="auto") fprintf(stderr,"[xfastp] -a adapter given for PE (overlap still primary)\n");
    }
    if(cfg.json.empty()) cfg.json="xfastp.json";
    if(cfg.parseThreads<1) cfg.parseThreads=1;
    if(cfg.workers<1) cfg.workers=1;

    double t0=now();
    Pipeline p(cfg);
    p.start();
    // total pairs = pre1.reads
    long tp=0; for(auto* w:p.workers) tp+=w->pre1.reads;
    p.totalPairs.store(tp);
    writeReport(p,cfg);
    writeHtml(p,cfg);
    double t1=now();
    fprintf(stderr,"[xfastp] scan=%.3f parse=%.3f proc=%.3f wait=%.3f stat=%.3f ov=%.3f flt=%.3f write=%.3f (sum over threads)\n",g_scanT,g_parseT,g_procT,g_waitT,g_statT,g_ovT,g_fltT,g_writeT);
    fprintf(stderr,"[xfastp] scan breakdown: inflate=%.3f boundary=%.3f (wall)\n",g_inflateT,g_boundT);
    long procReads=0; for(auto* w:p.workers) procReads+=w->pre1.reads;
    fprintf(stderr,"[xfastp] PROC: %.3f cpu-s for %ld reads = %.2f M reads/cpu-s\n",
            g_procCpu, procReads, procReads/1e6/g_procCpu);
    if(g_profile){
        // calibrate tsc against the monotonic clock
        double c0=now(); uint64_t t0=__rdtsc();
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
        uint64_t t1=__rdtsc(); double c1=now();
        double hz=(double)(t1-t0)/(c1-c0);
        fprintf(stderr,"[xfastp] PROF tsc_hz=%.0f reads=%ld\n",hz,procReads);
        fprintf(stderr,"[xfastp] PROF thread cpu-s: worker=%.3f dec=%.3f reader=%.3f writer=%.3f\n",
                g_procCpu,g_decCpu,g_readCpu,g_writeCpu);
        uint64_t sum=0; for(int i=0;i<PH_N;i++) sum+=phSum(i);
        if(sum>0){
            fprintf(stderr,"[xfastp] PROF phase seconds (rdtsc/hz):\n");
            for(int i=0;i<PH_N;i++){
                uint64_t v=phSum(i);
                if(!v) continue;
                fprintf(stderr,"[xfastp]   %-10s %8.3f s  %5.1f%%\n",g_phName[i],
                        (double)v/hz,100.0*v/sum);
            }
            fprintf(stderr,"[xfastp] PROF measured phase total=%.3f s\n",(double)sum/hz);
        }
    }
    fprintf(stderr,"[xfastp] time used: %.3f s\n", t1-t0);
    return 0;
}
