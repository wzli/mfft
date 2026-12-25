# mFFT

A minimalist, portable radix-2 Fast Fourier Transform library in C99 for small and embedded applications.

## Features & Limitations

### Features

- Forward 1D FFT (`fft`), inverse 1D FFT (`ifft`), strided 1D FFT (`fast_fourier_transform`), and separable 2D FFT (`fft_2d`).
- In-place radix-2 decimation-in-time (DIT) implementation operating on C99 `float complex` arrays.
- Inverse transforms are normalized by `1 / len` (1D) and `1 / (x_len * y_len)` (2D); forward transforms are unscaled.
- No dynamic memory allocation and no intermediate working buffers required.
- Compact core (~57 lines in [`mfft.c`](./mfft.c), 16 lines in [`mfft.h`](./mfft.h)).
- C99 compliant with no external dependencies beyond the standard library (`<assert.h>`, `<stdbool.h>`, `<complex.h>`, and `libm`).

### Limitations

- **Power-of-two sizes only:** `len`, `x_len`, and `y_len` must be powers of two. Non-power-of-two inputs abort via `assert` in builds without `-DNDEBUG`.
- **Current `len` and `stride` constraints on `master`:**
  - `fast_fourier_transform` asserts `data && len >= 0 && IS_POWER_OF_TWO(len) && stride >= 0`, but does not return early when `len <= 1` and does not reject `stride == 0`.
  - Passing `len == 1` (or `x_len == 1` / `y_len == 1` to `fft_2d`) causes an out-of-bounds read/write at `data[stride]`. Pass `len >= 2` (and `x_len >= 2`, `y_len >= 2`).
  - Passing `len == 0` is a no-op because `IS_POWER_OF_TWO(0)` evaluates to true and all loops are skipped.
  - Passing `stride == 0` aliases every element onto `data[0]` and corrupts it. Always pass `stride > 0`.
- **Single-precision only:** Uses `float complex` (`double` and fixed-point variants are not provided).
- **Numerical range and precision:** Twiddle factors are updated iteratively (`twiddle_factor *= rotation`) from repeated `csqrtf(rotation)` calls, which can accumulate rounding drift at large sizes. In `compute_butterfly_for_group`, `data[pair * stride]` is doubled in place, so intermediate values can overflow if `|Re|` or `|Im|` exceeds `FLT_MAX / 2`.
- **Header guard:** [`mfft.h`](./mfft.h) uses `#pragma once` (supported by GCC, Clang, and MSVC, though not part of strict ISO C99).

## API Reference

All functions are declared in [`mfft.h`](./mfft.h) and transform `data` in place.

| Function | Signature | Description |
| --- | --- | --- |
| `fast_fourier_transform` | `void fast_fourier_transform(float complex* data, int len, int stride, bool inverse)` | Strided 1D forward or inverse radix-2 DIT FFT. |
| `fft` | `static inline void fft(float complex* data, int len)` | Convenience wrapper for `fast_fourier_transform(data, len, 1, false)`. |
| `ifft` | `static inline void ifft(float complex* data, int len)` | Convenience wrapper for `fast_fourier_transform(data, len, 1, true)`. |
| `fft_2d` | `void fft_2d(float complex* data, int x_len, int y_len, bool inverse)` | Separable in-place 2D FFT on row-major data (`data[y * x_len + x]`). |

### Parameters

| Parameter | Type | Description & Constraints |
| --- | --- | --- |
| `data` | `float complex*` | Non-`NULL` pointer to the in-place complex buffer. Requires at least `(len - 1) * stride + 1` elements for 1D (when `len > 0`), or `x_len * y_len` row-major elements for 2D. |
| `len` | `int` | Number of samples in the 1D transform. Must be a power of two; use `len >= 2` on `master`. |
| `stride` | `int` | Element step between consecutive samples in `data`. Must be `> 0` (the assertion checks `stride >= 0`, but `0` corrupts `data[0]`). |
| `inverse` | `bool` | `false` for forward FFT (unscaled), `true` for inverse FFT (scaled by `1 / len` in 1D, `1 / (x_len * y_len)` in 2D). |
| `x_len` | `int` | Row width (number of columns) for `fft_2d`. Must be a power of two; use `x_len >= 2` on `master`. |
| `y_len` | `int` | Number of rows for `fft_2d`. Must be a power of two; use `y_len >= 2` on `master`. |

## Requirements

- C99 compiler with `<complex.h>` support (`Makefile` defaults to `gcc`)
- Standard C math library (`libm`, linked with `-lm`)
- `make` (optional, to build and run the included demo)

## Build, Run & Integration

### Building the Demo

```sh
make
./build/test
```

To remove build artifacts:

```sh
make clean
```

The [`Makefile`](./Makefile) defaults to `CC=gcc`, `CFLAGS=-std=c99 -Wall -Wextra -Wpedantic -Ofast -DDEBUG`, `LDLIBS=-lm`, and `BUILD_DIR=./build`. Because `-DNDEBUG` is not set, `assert()` precondition checks remain active. All variables (`BUILD_DIR`, `SRC_DIR`, `INC_DIR`, `CC`, `CFLAGS`, `CPPFLAGS`, `LDFLAGS`, `LDLIBS`, `MKDIR_P`) can be overridden on the command line (e.g., `make CC=clang BUILD_DIR=./out`).

### Integrating into Another Project

Drop [`mfft.h`](./mfft.h) and [`mfft.c`](./mfft.c) into your source tree, `#include "mfft.h"`, compile as C99, and link `-lm`:

```sh
gcc -std=c99 -O2 your_app.c mfft.c -lm -o your_app
```

## Usage

See [`mfft.h`](./mfft.h) and [`test.c`](./test.c) for the full API and runnable example.

```c
#include "mfft.h"

float complex data[1024]; // size must be a power of two (2^n)
fft(data, 1024);          // forward FFT in place
ifft(data, 1024);         // inverse FFT in place (scaled by 1/1024)

// Strided 1D FFT (every 2nd element)
fast_fourier_transform(data, 512, 2, false);

// Separable 2D FFT on a 32x16 row-major grid (element (x, y) at data[y * 32 + x])
float complex grid[32 * 16];
fft_2d(grid, 32, 16, false);
```

### Demo Output

The included [`test.c`](./test.c) program runs an 8-point `ifft`/`fft` round-trip starting from an impulse at frequency bin 1, then executes 10,000 back-to-back 1024-point `fft` calls. Sample output recorded from running the demo:

```text
make
./build/test

>>>
test input (time domain):
  n 0 re 1.000000 im 0.000000
  n 1 re 0.707107 im 0.707107
  n 2 re 0.000000 im 1.000000
  n 3 re -0.707107 im 0.707107
  n 4 re -1.000000 im 0.000000
  n 5 re -0.707107 im -0.707107
  n 6 re 0.000000 im -1.000000
  n 7 re 0.707107 im -0.707107
test output (freq domain):
  n 0 re 0.000000 im 0.000000
  n 1 re 8.000000 im 0.000000
  n 2 re 0.000000 im 0.000000
  n 3 re 0.000000 im -0.000000
  n 4 re 0.000000 im 0.000000
  n 5 re 0.000000 im 0.000000
  n 6 re 0.000000 im 0.000000
  n 7 re 0.000000 im 0.000000
benchmarking 1024 point FFT ...
  10000 iterations took 0.154513s
```

> **Note:** On `master`, the timing loop in [`test.c`](./test.c) does not reset `data` between iterations, so repeated unscaled forward FFTs grow in magnitude and overflow after several iterations.

## Project Structure

| File | Description |
| --- | --- |
| [`mfft.h`](./mfft.h) | Public API declarations (`fast_fourier_transform`, `fft`, `ifft`, `fft_2d`). |
| [`mfft.c`](./mfft.c) | Radix-2 DIT 1D and separable 2D FFT implementation. |
| [`test.c`](./test.c) | 8-point `ifft`/`fft` round-trip demo and 1024-point timing loop. |
| [`Makefile`](./Makefile) | Build and clean rules for `./build/test`. |
| [`LICENSE`](./LICENSE) | MIT License. |
| [`README.md`](./README.md) | Project documentation. |

## Related Repos

- [wzli/micro_image_utils](https://github.com/wzli/micro_image_utils) — Lightweight, portable C99 image processing library for embedded microcontrollers (zero dynamic allocation).
- [wzli/CodeMapLocalization](https://github.com/wzli/CodeMapLocalization) — Related project by the same author.

## License

MIT License — Copyright (c) 2020 WenZheng Li. See [`LICENSE`](./LICENSE) for the full text.
