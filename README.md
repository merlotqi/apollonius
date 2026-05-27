# Apollonius Circle Problem

A pure ANSI C library for solving the [Apollonius problem][apollonius]:
find circles tangent to any three given geometric objects — points, lines,
or circles.

[apollonius]: https://mathworld.wolfram.com/ApolloniusProblem.html

## Quick start

```c
#include "apollonius.h"
#include <stdio.h>

int main(void)
{
    apo_t        *apo = apo_init();
    apo_point     p1  = apo_point_make(0, 0);
    apo_point     p2  = apo_point_make(5, 5);
    apo_circle    c1  = apo_circle_make(30, 40, 10);
    unsigned int  i, n;

    apo_add_point(apo, &p1);
    apo_add_point(apo, &p2);
    apo_add_circle(apo, &c1);

    apo_solution_t *sol = NULL;
    if (apo_solve(apo, &sol) == APO_OK) {
        apo_solution_get_count(sol, &n);
        for (i = 0; i < n; i++) {
            const apo_circle *rc = apo_solution_get_circle(sol, i);
            printf("(%f, %f) r=%f\n", rc->center.x, rc->center.y, rc->radius);
        }
        apo_solution_destroy(sol);
    }
    apo_destroy(apo);
    return 0;
}
```

```
$ cc -std=c89 example.c -lapollonius -lm
$ ./a.out
(-39.913767, 44.913767) r=60.086233
(249.913767, -244.913767) r=349.913767
```

## Build

```bash
mkdir build && cd build
cmake ..
make
```

Build with tests:

```bash
cmake .. -DBUILD_TESTING=ON && make && ./apollonius_test
```

## API overview

| Category | Functions |
|----------|-----------|
| Lifecycle | `apo_init`, `apo_destroy`, `apo_clear` |
| Input | `apo_add_point`, `apo_add_line`, `apo_add_circle`, `apo_get_count` |
| Solve | `apo_solve` |
| Solution | `apo_solution_destroy`, `apo_solution_get_count`, `apo_solution_get_circle` |
| Error codes | `apo_error_t` — `APO_OK`, `APO_ERROR_FULL`, `APO_ERROR_NO_SOLUTION`, ... |
| Point math | `apo_point_make`, `apo_point_add`, `apo_point_sub`, `apo_point_scale`, `apo_point_mag`, `apo_point_dist`, `apo_point_dot`, `apo_point_cross`, `apo_point_rotate`, ... |
| Line math | `apo_line_make`, `apo_line_angle`, `apo_line_len`, `apo_line_closest_point`, `apo_line_dist_to_point`, ... |
| Circle math | `apo_circle_make`, `apo_circle_make_from_3_points`, `apo_circle_contains_point`, ... |

Full reference: [docs/apollonius.md](docs/apollonius.md)

## Requirements

- ANSI C (C89) compiler
- CMake 3.10+
- No external dependencies beyond libm

## License

MIT — see [LICENSE](LICENSE)
