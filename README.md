# xfastp: up to 7-fold faster FASTQ preprocessing — a research prototype

A fastp-compatible FASTQ preprocessor that keeps the same statistics, filters,
trimming and reports as fastp, but reorganizes the data path so that wall-clock
time approaches the cost of decompression alone. xfastp is a research prototype,
not a replacement for fastp; it exists to measure how much of the cost of FASTQ
preprocessing can be avoided without changing results.

xfastp is an optimization of fastp's design: it follows fastp's options, filters and
algorithms so that the output is comparable, but it does not link to or include any
fastp code. fastp is used as the baseline for the benchmarks and the compatibility
checks.

## How it works

Input is inflated by persistent decompression threads into 64 MB chunks. FASTQ
records are described by offsets into those chunks rather than being materialized
as objects, so parsing is pointer arithmetic with no per-record allocation. A
bounded ring of batches decouples the reader from a worker pool; workers run the
quality-control, duplication, trimming, filtering and statistics kernels and
compress their batch in parallel. A single writer flushes batches in input order,
so output is deterministic.

On 100 million human read pairs, xfastp is about **3.8x** faster than fastp 1.4.0 on
plain gzip input and **7.1x** on BGZF input, with byte-identical FASTQ output on the
tested option paths. See the paper at https://github.com/liqg/xfastp_paper for
the full benchmarks and the compatibility table.

![Figure 1. End-to-end throughput and CPU breakdown of xfastp and fastp 1.4.0.
(a-d) wall-clock time over the processing-thread grid for plain gzip and BGZF
input with uncompressed or gzip output; (e) per-role CPU at one processing
thread; (f) per-phase CPU at one processing thread.](docs/figure1.png)

## Installation

### Option 1: download the binary

Download the static Linux x86-64 binary from the
[latest release](https://github.com/liqg/xfastp/releases/latest):

```bash
curl -L -o xfastp \
  https://github.com/liqg/xfastp/releases/download/v0.1.0/xfastp-linux-x86_64-static-v0.1.0
chmod +x xfastp
./xfastp -i R1.fq.gz -I R2.fq.gz -o out1.fq -O out2.fq
```

It is fully statically linked (no runtime dependency on glibc or libstdc++), so
it runs on older systems such as CentOS 7. It requires a CPU with AVX2.

### Option 2: build from source

Requirements: a C++17 compiler with AVX2 support, nasm >= 2.14, autotools,
and libdeflate/zlib. Clone with submodules:

```bash
git clone --recurse-submodules https://github.com/liqg/xfastp.git
# or, if already cloned:
git submodule update --init --recursive
```

`make` builds ISA-L 2.32.1 from rapidgzip's embedded source into `build/isal`
(ISA-L 2.32.1 is required: rapidgzip passes a const dictionary to
`isal_inflate_set_dict`, which older versions do not accept), compiles the C
shim in `src/gzrapid.cpp`, and links a static `./xfastp`:

```bash
make
./xfastp -i R1.fq.gz -I R2.fq.gz -o out1.fq -O out2.fq
```

If nasm or libtoolize are not on PATH, set `NASM_PREFIX` / `LIBTOOL_PREFIX`.
`make clean` removes the build directory and the binary.

## Usage

```text
xfastp -i R1.gz [-I R2.gz] [-o out1.fq -O out2.fq] [-j report.json]
       [-w|--thread workers] [-d decomp_threads] [-c chunk_MB]  (default 4/1/64)
```

Options mirror fastp's; `--profile` prints a per-phase timing breakdown.

## Layout

- src/xfastp.cpp — the preprocessor
- src/gzrapid.cpp — C shim around rapidgzip's parallel gzip reader
- xfastp_paper/ — manuscript, figures, benchmarks and compatibility checks (separate repository: https://github.com/liqg/xfastp_paper)

## License

MIT — see LICENSE.
