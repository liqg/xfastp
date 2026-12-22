# xfastp: build from source. All paths are relative to this Makefile.
ROOT   := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
ISAL   := $(ROOT)/build/isal
RGINC  := $(ROOT)/deps/rapidgzip/librapidarchive/src
BUILD  := $(ROOT)/build

CXX        := g++
CXXFLAGS   := -O3 -std=gnu++17 -mavx2 -Wno-attributes -DNDEBUG \
              -I$(RGINC) -I$(ROOT)/deps/rapidgzip/librapidarchive/src/external/isa-l/include
# rapidgzip uses its embedded ISA-L 2.32.1 as the DEFLATE backend (see src/gzrapid.cpp)
RGFLAGS    := -DLIBRAPIDARCHIVE_WITH_ISAL
# Link fully static: no runtime dependency on glibc/libstdc++, so the binary
# runs on older systems (e.g. CentOS 7) like the genlens release build.
LDFLAGS    := -static $(ISAL)/lib/libisal.a -ldeflate -lz -lpthread

TARGET := $(ROOT)/xfastp
OBJ    := $(BUILD)/gzrapid_isal.o

all: $(TARGET)

# ISA-L 2.32.1 from rapidgzip's embedded submodule (built into build/isal)
$(ISAL)/lib/libisal.a:
	$(ROOT)/scripts/build_isal.sh

$(BUILD):
	mkdir -p $(BUILD)

# Compile the rapidgzip C shim from source; do not ship a prebuilt .o.
$(OBJ): $(ROOT)/src/gzrapid.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(RGFLAGS) -c $< -o $@

$(TARGET): $(ROOT)/src/xfastp.cpp $(OBJ) $(ISAL)/lib/libisal.a
	$(CXX) $(CXXFLAGS) -o $@ $(ROOT)/src/xfastp.cpp $(OBJ) $(LDFLAGS)

clean:
	rm -rf $(BUILD) $(TARGET)

.PHONY: all clean
