#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const size_t ALIGNMENT = 4096;
static const size_t CACHE_SIZE_KB = 32770;
static volatile double cache_sink = 0.0;

struct Config {
  int n;
  int tsteps;
  int repeats;
  int use_hotspot;
};

static size_t index_3d(int i, int j, int k, int n) {
  return ((size_t)i * (size_t)n + (size_t)j) * (size_t)n + (size_t)k;
}

static int parse_positive_int(const char* text, int* value) {
  char* end = NULL;
  long parsed;

  errno = 0;
  parsed = strtol(text, &end, 10);
  if (errno != 0 || end == text || *end != '\0' || parsed <= 0 ||
      parsed > INT_MAX) {
    return 0;
  }

  *value = (int)parsed;
  return 1;
}

static int parse_arguments(int argc, char** argv, struct Config* config) {
  config->n = 120;
  config->tsteps = 500;
  config->repeats = 1;
  config->use_hotspot = 0;

  if (argc > 5) return 0;
  if (argc >= 2 && !parse_positive_int(argv[1], &config->n)) return 0;
  if (argc >= 3 && !parse_positive_int(argv[2], &config->tsteps)) return 0;
  if (argc >= 4 && !parse_positive_int(argv[3], &config->repeats)) return 0;

  if (argc == 5) {
    if (strcmp(argv[4], "polybench") == 0) {
      config->use_hotspot = 0;
    } else if (strcmp(argv[4], "hotspot") == 0) {
      config->use_hotspot = 1;
    } else {
      return 0;
    }
  }

  if (config->n < 3) return 0;
  return 1;
}

static int point_count_for_grid(int n, size_t* point_count) {
  size_t extent = (size_t)n;
  size_t square;

  if (extent > SIZE_MAX / extent) return 0;
  square = extent * extent;
  if (square > SIZE_MAX / extent) return 0;
  *point_count = square * extent;
  if (*point_count > SIZE_MAX / sizeof(double)) return 0;
  return 1;
}

static double* allocate_double_array(size_t point_count) {
  void* memory = NULL;
  if (posix_memalign(&memory, ALIGNMENT, point_count * sizeof(double)) != 0) {
    return NULL;
  }
  return (double*)memory;
}

static double hotspot_value(int i, int j, int k, int n) {
  double center = 0.5 * (double)(n - 1);
  double scale = 1.0 / (double)(n - 1);
  double x = ((double)i - center) * scale;
  double y = ((double)j - center) * scale;
  double z = ((double)k - center) * scale;
  return exp(-80.0 * (x * x + y * y + z * z));
}

static long double hotspot_value_long_double(int i, int j, int k, int n) {
  long double center = 0.5L * (long double)(n - 1);
  long double scale = 1.0L / (long double)(n - 1);
  long double x = ((long double)i - center) * scale;
  long double y = ((long double)j - center) * scale;
  long double z = ((long double)k - center) * scale;
  return expl(-80.0L * (x * x + y * y + z * z));
}

static void initialize_arrays(double* a, double* b, int n, int use_hotspot) {
  int i;
  int j;
  int k;

  for (i = 0; i < n; ++i) {
    for (j = 0; j < n; ++j) {
      for (k = 0; k < n; ++k) {
        size_t index = index_3d(i, j, k, n);
        double value;

        if (use_hotspot) {
          value = hotspot_value(i, j, k, n);
        } else {
          value = (double)(i + j + (n - k)) * 10.0 / (double)n;
        }

        a[index] = value;
        b[index] = value;
      }
    }
  }
}

static void heat3d_sweep(const double* source, double* destination, int n) {
  size_t row_stride = (size_t)n;
  size_t plane_stride = row_stride * row_stride;
  int i;
  int j;
  int k;

  for (i = 1; i < n - 1; ++i) {
    for (j = 1; j < n - 1; ++j) {
      size_t center = index_3d(i, j, 1, n);

      for (k = 1; k < n - 1; ++k, ++center) {
        destination[center] =
            0.125 * (source[center + plane_stride] -
                     2.0 * source[center] + source[center - plane_stride]) +
            0.125 * (source[center + row_stride] -
                     2.0 * source[center] + source[center - row_stride]) +
            0.125 * (source[center + 1] -
                     2.0 * source[center] + source[center - 1]) +
            source[center];
      }
    }
  }
}

static void heat3d(double* a, double* b, int n, int tsteps) {
  int t;
  for (t = 0; t < tsteps; ++t) {
    heat3d_sweep(a, b, n);
    heat3d_sweep(b, a, n);
  }
}

static void reference_sweep_long_double(const long double* source,
                                        long double* destination,
                                        int n) {
  size_t row_stride = (size_t)n;
  size_t plane_stride = row_stride * row_stride;
  int i;
  int j;
  int k;

  for (i = 1; i < n - 1; ++i) {
    for (j = 1; j < n - 1; ++j) {
      size_t center = index_3d(i, j, 1, n);

      for (k = 1; k < n - 1; ++k, ++center) {
        destination[center] =
            0.125L * (source[center + plane_stride] -
                      2.0L * source[center] + source[center - plane_stride]) +
            0.125L * (source[center + row_stride] -
                      2.0L * source[center] + source[center - row_stride]) +
            0.125L * (source[center + 1] -
                      2.0L * source[center] + source[center - 1]) +
            source[center];
      }
    }
  }
}

static int validate_heat3d(double* max_error) {
  const int n = 9;
  const int tsteps = 4;
  const size_t point_count = (size_t)n * (size_t)n * (size_t)n;
  double* a = allocate_double_array(point_count);
  double* b = allocate_double_array(point_count);
  long double* reference_a =
      (long double*)malloc(point_count * sizeof(long double));
  long double* reference_b =
      (long double*)malloc(point_count * sizeof(long double));
  int t;
  int i;
  int j;
  int k;
  int valid = 1;

  if (a == NULL || b == NULL || reference_a == NULL || reference_b == NULL) {
    free(a);
    free(b);
    free(reference_a);
    free(reference_b);
    return 0;
  }

  for (i = 0; i < n; ++i) {
    for (j = 0; j < n; ++j) {
      for (k = 0; k < n; ++k) {
        size_t index = index_3d(i, j, k, n);
        a[index] = hotspot_value(i, j, k, n);
        b[index] = a[index];
        reference_a[index] = hotspot_value_long_double(i, j, k, n);
        reference_b[index] = reference_a[index];
      }
    }
  }

  heat3d(a, b, n, tsteps);
  for (t = 0; t < tsteps; ++t) {
    reference_sweep_long_double(reference_a, reference_b, n);
    reference_sweep_long_double(reference_b, reference_a, n);
  }

  *max_error = 0.0;
  for (i = 0; i < (int)point_count; ++i) {
    double error = fabs(a[i] - (double)reference_a[i]);
    if (error > *max_error) *max_error = error;
  }

  if (*max_error > 1.0e-12) valid = 0;

  free(a);
  free(b);
  free(reference_a);
  free(reference_b);
  return valid;
}

static int flush_cache(void) {
  size_t element_count = CACHE_SIZE_KB * 1024U / sizeof(double);
  double* buffer = (double*)calloc(element_count, sizeof(double));
  double sum = 0.0;
  size_t i;

  if (buffer == NULL) return 0;
  for (i = 0; i < element_count; ++i) sum += buffer[i];
  cache_sink = sum;
  free(buffer);
  return 1;
}

static double current_seconds(void) {
  struct timespec time_value;
  if (clock_gettime(CLOCK_MONOTONIC, &time_value) != 0) return -1.0;
  return (double)time_value.tv_sec + (double)time_value.tv_nsec * 1.0e-9;
}

static long double checksum(const double* values, size_t point_count) {
  long double result = 0.0L;
  size_t i;
  for (i = 0; i < point_count; ++i) result += (long double)values[i];
  return result;
}

int main(int argc, char** argv) {
  struct Config config;
  size_t point_count;
  double* a;
  double* b;
  double minimum_time = DBL_MAX;
  double total_time = 0.0;
  double validation_error = 0.0;
  size_t interior_extent;
  size_t sweep_count;
  long double updates;
  long double final_checksum;
  int repeat;

  if (!parse_arguments(argc, argv, &config)) {
    fprintf(stderr,
            "usage: %s [N] [TSTEPS] [REPEATS] [polybench|hotspot]\n",
            argv[0]);
    return EXIT_FAILURE;
  }

  if (!point_count_for_grid(config.n, &point_count)) {
    fprintf(stderr, "error: grid size is too large\n");
    return EXIT_FAILURE;
  }

  if (!validate_heat3d(&validation_error)) {
    fprintf(stderr, "error: validation failed, max error = %.17g\n",
            validation_error);
    return EXIT_FAILURE;
  }

  a = allocate_double_array(point_count);
  b = allocate_double_array(point_count);
  if (a == NULL || b == NULL) {
    fprintf(stderr, "error: cannot allocate Heat-3D arrays\n");
    free(a);
    free(b);
    return EXIT_FAILURE;
  }

  for (repeat = 0; repeat < config.repeats; ++repeat) {
    double start;
    double stop;
    double elapsed;

    initialize_arrays(a, b, config.n, config.use_hotspot);
    if (!flush_cache()) {
      fprintf(stderr, "error: cannot allocate cache-flush buffer\n");
      free(a);
      free(b);
      return EXIT_FAILURE;
    }

    start = current_seconds();
    heat3d(a, b, config.n, config.tsteps);
    stop = current_seconds();
    if (start < 0.0 || stop < 0.0 || stop <= start) {
      fprintf(stderr, "error: invalid timer result\n");
      free(a);
      free(b);
      return EXIT_FAILURE;
    }

    elapsed = stop - start;
    if (elapsed < minimum_time) minimum_time = elapsed;
    total_time += elapsed;
  }

  interior_extent = (size_t)(config.n - 2);
  sweep_count = (size_t)config.tsteps * 2U;
  updates = (long double)interior_extent * (long double)interior_extent *
            (long double)interior_extent * (long double)sweep_count;
  final_checksum = checksum(a, point_count);

  printf("N=%d\n", config.n);
  printf("tsteps=%d\n", config.tsteps);
  printf("sweeps=%zu\n", sweep_count);
  printf("repeats=%d\n", config.repeats);
  printf("initialization=%s\n", config.use_hotspot ? "hotspot" : "polybench");
  printf("validation_max_error=%.17g\n", validation_error);
  printf("minimum_seconds=%.6f\n", minimum_time);
  printf("average_seconds=%.6f\n", total_time / (double)config.repeats);
  printf("million_updates_per_second=%.6f\n",
         (double)(updates / (long double)minimum_time / 1.0e6L));
  printf("checksum=%.17Lg\n", final_checksum);

  free(a);
  free(b);
  return EXIT_SUCCESS;
}
