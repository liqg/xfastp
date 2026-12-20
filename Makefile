# xfastp: build from source. All paths are relative to this Makefile.
ROOT   := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
ISAL   := $(ROOT)/deps/rapidgzip/librapidarchive/src/external/isa-l
RGINC  := $(ROOT)/deps/rapidgzip/librapidarchive/src
BUILD  := $(ROOT)/build

CXX        := g++
CXXFLAGS   := -O3 -std=gnu++17 -mavx2 -Wno-attributes -DNDEBUG \
              -I$(RGINC) -I$(ISAL)/include
# rapidgzip uses its embedded ISA-L 2.32.1 as the DEFLATE backend (see src/gzrapid.cpp)
RGFLAGS    := -DLIBRAPIDARCHIVE_WITH_ISAL
LDFLAGS    := -L$(ISAL)/.libs -lisal -ldeflate -lz -lpthread

TARGET := $(ROOT)/xfastp
OBJ    := $(BUILD)/gzrapid_isal.o

all: $(TARGET)

$(BUILD):
	mkdir -p $(BUILD)

# Compile the rapidgzip C shim from source; do not ship a prebuilt .o.
$(OBJ): $(ROOT)/src/gzrapid.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(RGFLAGS) -c $< -o $@

$(TARGET): $(ROOT)/src/xfastp.cpp $(OBJ)
	$(CXX) $(CXXFLAGS) -o $@ $(ROOT)/src/xfastp.cpp $(OBJ) $(LDFLAGS)

clean:
	rm -rf $(BUILD) $(TARGET)

.PHONY: all clean
