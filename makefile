# files
SRCS := main.c matrix.c cmdline.c algorithms/algorithms.c algorithms/naive.c \
        algorithms/simd.c algorithms/tiled.c algorithms/strassen.c
OBJS := $(patsubst %.c,%.o,$(SRCS))
DEPS := $(patsubst %.c,%.d,$(SRCS))

SRCS_DIR    := src
INCLUDE_DIR := include
BUILD_DIR   := build
DEPS_DIR    := deps
OBJS_DIR    := objs
TARGET      := mat_mult_prog

# compilation stuff
CC := gcc

# simd.c uses AVX2 + FMA intrinsics, which stock x86-64 gcc does not enable.
# Override on a machine without AVX2 (the simd kernel will then not build).
ARCH_FLAGS ?= -mavx2 -mfma

# extra flags for experiments, e.g. make CFLAGS_EXTRA=-DSTRASSEN_CUTOFF=128
CFLAGS_EXTRA ?=

ifeq ($(DEBUG), true)
	OPTIMIZATION_LEVEL ?= 0
	CFLAGS := -Wall -fopenmp -I$(INCLUDE_DIR) -MMD -MP -O$(OPTIMIZATION_LEVEL) -g $(ARCH_FLAGS) $(CFLAGS_EXTRA)
else
	OPTIMIZATION_LEVEL ?= 2
	CFLAGS := -Wall -fopenmp -I$(INCLUDE_DIR) -MMD -MP -O$(OPTIMIZATION_LEVEL) $(ARCH_FLAGS) $(CFLAGS_EXTRA)
endif

# Build the OpenBLAS reference kernel only when cblas.h is actually available,
# so a machine without libopenblas-dev still compiles every other kernel.
# Force with USE_OPENBLAS=1 or USE_OPENBLAS=0.
USE_OPENBLAS ?= $(shell $(CC) -E -include cblas.h -x c /dev/null $(CFLAGS_EXTRA) >/dev/null 2>&1 && echo 1 || echo 0)

CFLAGS  += -DUSE_OPENBLAS=$(USE_OPENBLAS)
LDFLAGS := -fopenmp
ifeq ($(USE_OPENBLAS),1)
LDFLAGS += -Wl,--no-as-needed -lopenblas
endif
LDLIBS  := -lm

# begin directives
SRC_FILES := $(addprefix $(SRCS_DIR)/,$(SRCS))
OBJ_FILES := $(addprefix $(BUILD_DIR)/$(OBJS_DIR)/,$(OBJS))
DEP_FILES := $(addprefix $(BUILD_DIR)/$(DEPS_DIR)/,$(DEPS))

-include $(DEP_FILES)

# compilation
.DEFAULT_GOAL := $(BUILD_DIR)/$(TARGET)
$(BUILD_DIR)/$(TARGET): $(OBJ_FILES)
	@mkdir -p $(BUILD_DIR)
	$(CC) $(LDFLAGS) $(OBJ_FILES) -o $(BUILD_DIR)/$(TARGET) $(LDLIBS)

$(BUILD_DIR)/$(OBJS_DIR)/%.o: $(SRCS_DIR)/%.c
	@mkdir -p $(dir $@)
	@mkdir -p $(patsubst $(BUILD_DIR)/$(OBJS_DIR)/%,$(BUILD_DIR)/$(DEPS_DIR)/%,$(dir $@))
	$(CC) $(CFLAGS) -c $< -MF $(patsubst $(SRCS_DIR)/%.c,$(BUILD_DIR)/$(DEPS_DIR)/%.d,$<) -o $@

# helpers
.PHONY: clean run run-perf run-debug bench

ALGO        ?= naive-ikj
MAT_SIZE    ?= 512
NUM_THREADS ?= 1
REPS        ?= 3

RUN_CMD := ./$(BUILD_DIR)/$(TARGET) $(ALGO) $(MAT_SIZE) $(NUM_THREADS) $(REPS)

run:
	$(RUN_CMD)

run-perf:
	perf stat -e LLC-loads,LLC-load-misses $(RUN_CMD)

run-debug:
	gdb --args $(RUN_CMD)

# full benchmark sweep, writes results.csv
bench: $(BUILD_DIR)/$(TARGET)
	./scripts/benchmark.sh

clean:
	rm -rf $(BUILD_DIR)
