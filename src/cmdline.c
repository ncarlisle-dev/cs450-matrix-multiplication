#include <cmdline.h>

#include <assert.h>
#include <string.h>
#include <stdio.h>

typedef struct
{
    const char* const key;
    const mma_t       algo;
} _cmdline_algo_entry_t;

static const _cmdline_algo_entry_t _CMDLINE_ALGO_MAP[NUM_MMAS] = {
    { "naive-ijk", MMA_NAIVE_IJK, },
    { "naive-ikj", MMA_NAIVE_IKJ, },
    { "naive-jik", MMA_NAIVE_JIK, },
    { "naive-jki", MMA_NAIVE_JKI, },
    { "naive-kij", MMA_NAIVE_KIJ, },
    { "naive-kji", MMA_NAIVE_KJI, },
    { "strassen",  MMA_STRASSEN,  },
    { "simd",      MMA_SIMD,      },
    { "openblas",  MMA_OPENBLAS,  },
    { "tiled",     MMA_TILED,     },
};

static mma_t _get_algo_by_key(const char* const key)
{
    for (int i = 0; i < NUM_MMAS; i++)
        if (strcmp(_CMDLINE_ALGO_MAP[i].key, key) == 0)
            return _CMDLINE_ALGO_MAP[i].algo;

    return MMA_INVALID;
}

const char* cmdline_algo_name(const mma_t algo)
{
    for (int i = 0; i < NUM_MMAS; i++)
        if (_CMDLINE_ALGO_MAP[i].algo == algo)
            return _CMDLINE_ALGO_MAP[i].key;

    return "unknown";
}

const char* cmdline_get_args(
    const int argc,
    const char* const argv[],
    cmdline_args_t* const args
)
{
    /* defaults */
    args->reps   = 1;
    args->verify = 0;

    /*
     * Positional arguments are <algorithm> <size> <threads> [reps]; --verify
     * may appear anywhere after the program name. Collect the positionals
     * first so the flag's position does not matter.
     */
    const char* positional[4] = { NULL, NULL, NULL, NULL };
    int positional_count = 0;

    for (int i = 1; i < argc; i++)
    {
        if (strcmp(argv[i], "--verify") == 0)
        {
            args->verify = 1;
            continue;
        }

        if (positional_count >= 4)
            return "Too many arguments. Usage: <algorithm> <size> <threads> [reps] [--verify]";

        positional[positional_count++] = argv[i];
    }

    if (positional_count < 3)
        return "Usage: <algorithm> <size> <threads> [reps] [--verify]";

    /* get algorithm */
    const mma_t algo = _get_algo_by_key(positional[0]);

    if (algo == MMA_INVALID)
        return "Invalid algorithm.";

    /* get matrix size */
    mat_size_t size;
    if (sscanf(positional[1], "%hu", &size) != 1 || size == 0)
        return "Invalid size.";

    /* get number of threads */
    unsigned short num_threads = 1;
    if (sscanf(positional[2], "%hu", &num_threads) != 1 || num_threads == 0)
        return "Invalid number of threads.";

    /* get repetitions, if given */
    if (positional_count == 4)
    {
        unsigned short reps = 1;
        if (sscanf(positional[3], "%hu", &reps) != 1 || reps == 0)
            return "Invalid repetition count.";

        args->reps = reps;
    }

    /* return args */
    args->mat_size    = size;
    args->mult_algo   = algo;
    args->num_threads = num_threads;
    return NULL;
}
