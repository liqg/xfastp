# xfastp

A fastp-compatible FASTQ preprocessor that keeps the same statistics, filters,
trimming and reports as fastp, but reorganizes the data path so that wall-clock
time approaches the cost of decompression alone.

xfastp is an independent implementation: it does not link to or include any fastp
code. fastp is used only as a baseline and a compatibility reference.

## How it works

Input is inflated by persistent decompression threads into 64 MB chunks. FASTQ
records are described by offsets into those chunks rather than being materialized
as objects, so parsing is pointer arithmetic with no per-record allocation. A
bounded ring of batches decouples the reader from a worker pool; workers run the
quality-control, duplication, trimming, filtering and statistics kernels and
compress their batch in parallel. A single writer flushes batches in input order,
so output is deterministic.

On 100 million human read pairs, xfastp is about 3.5x faster than fastp 1.4.0 on
plain gzip input and 6.6x on BGZF input, with byte-identical FASTQ output on the
tested option paths. See the paper in xfastp_paper/ for the full benchmarks and
the compatibility table.

## Building

Requirements: a C++17 compiler with AVX2 support, rapidgzip
(github.com/mxmlnkn/rapidgzip, used through the small C shim in src/gzrapid.cpp),
and libdeflate/zlib. rapidgzip embeds ISA-L 2.32.1 as its DEFLATE backend; xfastp
builds and links against that embedded copy, so no separate ISA-L install is
needed. Note that ISA-L 2.32.1 is required: rapidgzip passes a const dictionary
to isal_inflate_set_dict, which older ISA-L versions do not accept.

The Makefile expects rapidgzip under deps/rapidgzip (with its submodules
initialized: git submodule update --init --recursive). It compiles the shim from
source and produces ./xfastp:

```bash
make
./xfastp -i R1.fq.gz -I R2.fq.gz -o out1.fq -O out2.fq
```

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
- xfastp_paper/ — manuscript, figures, benchmarks and compatibility checks (separate git repository)

## License

MIT — see LICENSE.
