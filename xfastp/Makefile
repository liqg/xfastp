ROOT := /mnt/nfsp4/projects/liqg/00/xfastp
ISAL := $(ROOT)/deps/isalfork
RG   := $(ROOT)/rg
CXX  := g++
CXXFLAGS := -O3 -std=gnu++17 -mavx2 -Wno-attributes -DNDEBUG \
            -I$(ROOT)/rapidgzip/librapidarchive/src -I$(ISAL)/include
LDFLAGS := -L$(ISAL)/lib -lisal -ldeflate -lz -lpthread

all: xfastp

xfastp: xfastp.cpp $(RG)/gzrapid_isal.o
	$(CXX) $(CXXFLAGS) -o $@ xfastp.cpp $(RG)/gzrapid_isal.o $(LDFLAGS)

clean:
	rm -f xfastp
