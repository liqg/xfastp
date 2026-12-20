#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>

#include "rapidgzip/ParallelGzipReader.hpp"
#include "rapidgzip/IndexFileFormat.hpp"
#include "filereader/Standard.hpp"

extern "C" {

using namespace rapidgzip;

struct GzReader {
    std::unique_ptr<ParallelGzipReader<>> reader;
};

GzReader*
gzreader_open(const char* path, int threads)
{
    auto* gz = new GzReader();
    try {
        auto par = threads > 0 ? static_cast<size_t>(threads) : size_t{0};
        auto fr = std::make_unique<StandardFileReader>(path);
        gz->reader = std::make_unique<ParallelGzipReader<>>(std::move(fr), par);
    } catch (...) {
        delete gz;
        return nullptr;
    }
    return gz;
}

int64_t
gzreader_read(GzReader* gz, void* buf, int64_t size)
{
    try {
        return static_cast<int64_t>(gz->reader->read(static_cast<char*>(buf),
                                                      static_cast<size_t>(size)));
    } catch (...) {
        return -1;
    }
}

int64_t
gzreader_tell(GzReader* gz)
{
    try {
        return static_cast<int64_t>(gz->reader->tell());
    } catch (...) {
        return -1;
    }
}

int64_t
gzreader_size(GzReader* gz)
{
    try {
        auto s = gz->reader->size();
        return s ? static_cast<int64_t>(*s) : -1;
    } catch (...) {
        return -1;
    }
}

int
gzreader_import_index(GzReader* gz, const char* path)
{
    try {
        gz->reader->setKeepIndex( true );
        gz->reader->importIndex( std::make_unique<StandardFileReader>( path ) );
        return 0;
    } catch (...) {
        return -1;
    }
}

int
gzreader_export_index(GzReader* gz, const char* path)
{
    try {
        FILE* f = std::fopen( path, "wb" );
        if (!f) return -1;
        const auto writer = [&]( const void* p, size_t n ) {
            if ( std::fwrite( p, 1, n, f ) != n )
                throw std::runtime_error( "index write failed" );
        };
        gz->reader->exportIndex( writer, rapidgzip::IndexFormat::INDEXED_GZIP );
        std::fclose( f );
        return 0;
    } catch (...) {
        return -1;
    }
}

void
gzreader_close(GzReader* gz)
{
    if (gz) {
        delete gz;
    }
}

} /* extern "C" */
