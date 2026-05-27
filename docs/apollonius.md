# Apollonius API Reference

## Types

### apo_point

```c
typedef struct {
    double x;
    double y;
    int    valid;
} apo_point;
```

A 2-D point or vector.  The `valid` flag is non-zero for a normal point.
An invalid point signals "no result" and is produced when the point would
contain NaN or Inf coordinates.

### apo_line

```c
typedef struct {
    apo_point begin;
    apo_point end;
} apo_line;
```

A directed line segment.  Many functions accept a `limited` parameter:
non-zero means the line is treated as a **segment** bounded by begin..end;
zero means it is treated as an **infinite** line.

### apo_circle

```c
typedef struct {
    apo_point center;
    double    radius;
} apo_circle;
```

A circle defined by its center point and radius.

### apo_t

Opaque type.  Holds up to three geometric objects (the input to the
Apollonius problem).  Created by `apo_init()`, freed by `apo_destroy()`.

### apo_solution_t

Opaque type.  Holds the result circles after a successful solve.
Obtained from `apo_solve()`, freed by `apo_solution_destroy()`.

### apo_error_t

```c
typedef enum {
    APO_OK = 0,
    APO_ERROR_NULL_POINTER,
    APO_ERROR_FULL,
    APO_ERROR_INSUFFICIENT,
    APO_ERROR_NO_SOLUTION,
    APO_ERROR_INVALID_ARGUMENT,
    APO_ERROR_INDEX_OUT_OF_BOUNDS
} apo_error_t;
```

Every function that can fail returns an `apo_error_t`.  Zero (`APO_OK`) means
success; any other value is the reason for failure.

| Code | Meaning |
|------|---------|
| `APO_OK` | Success |
| `APO_ERROR_NULL_POINTER` | NULL passed where a pointer is required |
| `APO_ERROR_FULL` | Problem already has three objects |
| `APO_ERROR_INSUFFICIENT` | Fewer than three objects — cannot solve |
| `APO_ERROR_NO_SOLUTION` | No tangent circle exists for this input |
| `APO_ERROR_INVALID_ARGUMENT` | NaN, Inf, or otherwise unusable value |
| `APO_ERROR_INDEX_OUT_OF_BOUNDS` | Solution index out of range |

---

## Problem Lifecycle

### apo_init

```c
apo_t *apo_init(void);
```

Create a new problem instance.  Returns NULL on memory allocation failure.
The returned object must be freed with `apo_destroy()`.

### apo_destroy

```c
void apo_destroy(apo_t *apo);
```

Free a problem instance and all associated resources.  Safe to call with NULL.

### apo_clear

```c
apo_error_t apo_clear(apo_t *apo);
```

Remove all objects from the problem so it can be reused with a new set of
inputs.  Returns `APO_OK` or `APO_ERROR_NULL_POINTER`.

---

## Adding Objects

Exactly three objects must be added before calling `apo_solve()`.  Any
combination of points, lines, and circles is valid.

### apo_add_point

```c
apo_error_t apo_add_point(apo_t *apo, const apo_point *p);
```

Add a point to the problem.  `p` must be valid (`p->valid != 0`).

Returns:
- `APO_OK` — point added
- `APO_ERROR_NULL_POINTER` — `apo` or `p` is NULL
- `APO_ERROR_FULL` — already have three objects
- `APO_ERROR_INVALID_ARGUMENT` — `p->valid` is zero or coordinates are NaN/Inf

### apo_add_line

```c
apo_error_t apo_add_line(apo_t *apo, const apo_line *l);
```

Add a line to the problem.

Returns:
- `APO_OK` — line added
- `APO_ERROR_NULL_POINTER` — `apo` or `l` is NULL
- `APO_ERROR_FULL` — already have three objects

### apo_add_circle

```c
apo_error_t apo_add_circle(apo_t *apo, const apo_circle *c);
```

Add a circle to the problem.

Returns the same codes as `apo_add_line()`.

### apo_get_count

```c
unsigned int apo_get_count(const apo_t *apo);
```

Number of objects currently in the problem (0..3).  Returns 0 if `apo` is NULL.

---

## Solving

### apo_solve

```c
apo_error_t apo_solve(const apo_t *apo, apo_solution_t **solution);
```

Solve the Apollonius problem.  On success (`APO_OK`), `*solution` is set to
a new `apo_solution_t` which must be freed with `apo_solution_destroy()`.

Returns:
- `APO_OK` — at least one tangent circle found
- `APO_ERROR_NULL_POINTER` — `apo` or `solution` is NULL
- `APO_ERROR_INSUFFICIENT` — fewer than three objects were added
- `APO_ERROR_NO_SOLUTION` — no tangent circle exists for the given inputs

Note: on any error, `*solution` is set to NULL and no allocation is leaked.

### apo_solution_destroy

```c
void apo_solution_destroy(apo_solution_t *solution);
```

Free a solution returned by `apo_solve()`.  Safe to call with NULL.

### apo_solution_get_count

```c
apo_error_t apo_solution_get_count(const apo_solution_t *solution,
                                    unsigned int *count);
```

Write the number of circles in the solution to `*count`.

Returns:
- `APO_OK` — count written
- `APO_ERROR_NULL_POINTER` — `solution` or `count` is NULL

### apo_solution_get_circle

```c
const apo_circle *apo_solution_get_circle(const apo_solution_t *solution,
                                           unsigned int idx);
```

Return a pointer to the idx-th circle (0-based).  The pointer is valid until
`apo_solution_destroy()` is called.  Returns NULL if `solution` is NULL or
`idx` is out of bounds.

### apo_version

```c
const char *apo_version(void);
```

Library version string, e.g. `"1.0.0"`.

---

## Point Functions

### Construction

```c
apo_point apo_point_make(double x, double y);
```

Construct a point from Cartesian coordinates.  Returns an invalid point
(`valid == 0`) if x or y is NaN or Inf.

```c
apo_point apo_point_make_polar(double radius, double angle);
```

Construct a point from polar coordinates (radius, angle in radians).

```c
apo_point apo_point_mid(apo_point a, apo_point b);
```

Midpoint of `a` and `b`: `(a + b) / 2`.

### Arithmetic

Functions without `_to` return a new point and leave arguments unchanged.
Functions with `_to` modify the first argument in place (equivalent to
`+=`, `-=`, `*=`, `/=` for points).

```c
apo_point apo_point_add(apo_point a, apo_point b);   /* a + b  */
apo_point apo_point_sub(apo_point a, apo_point b);   /* a - b  */
apo_point apo_point_scale(apo_point a, double s);    /* a * s  */
apo_point apo_point_div(apo_point a, double s);      /* a / s  */

void apo_point_add_to(apo_point *a, apo_point b);    /* a += b */
void apo_point_sub_to(apo_point *a, apo_point b);    /* a -= b */
void apo_point_scale_to(apo_point *a, double s);     /* a *= s */
void apo_point_div_to(apo_point *a, double s);       /* a /= s */
```

### Comparison

```c
int apo_point_eq(apo_point a, apo_point b);
```

Non-zero if `a` and `b` are exactly equal (both coordinates match).

```c
int apo_point_eq_fuzzy(apo_point a, apo_point b);
```

Non-zero if `a` and `b` are equal within `APO_TOLERANCE` (1e-9).

```c
int apo_point_is_valid(apo_point p);
```

Non-zero when the point was constructed with finite coordinates.

### Vector Operations

```c
double apo_point_mag(apo_point p);
```

Magnitude (length) of the vector from the origin: `sqrt(x*x + y*y)`.

```c
double apo_point_angle(apo_point p);
```

Angle in radians measured from the positive x-axis, range [0, 2*PI).

```c
double apo_point_dist(apo_point a, apo_point b);
```

Euclidean distance between `a` and `b`.

```c
double apo_point_dot(apo_point a, apo_point b);
```

Dot product: `a.x * b.x + a.y * b.y`.

```c
double apo_point_cross(apo_point a, apo_point b);
```

2-D cross product: `a.x * b.y - a.y * b.x`.

### Rotation

```c
void apo_point_rotate(apo_point *p, double angle);
```

Rotate `p` around the origin by `angle` radians (counter-clockwise).

```c
void apo_point_rotate_around(apo_point *p, double angle, apo_point center);
```

Rotate `p` around an arbitrary center point by `angle` radians.

---

## Line Functions

### Construction

```c
apo_line apo_line_make(apo_point begin, apo_point end);
```

Construct a line segment from two endpoints.

```c
apo_line apo_line_make_xy(double x1, double y1, double x2, double y2);
```

Construct a line segment from four coordinates.

### Geometry

```c
double apo_line_angle(apo_line l);
```

Angle of the line in radians, measured from begin to end.

```c
double apo_line_len(apo_line l);
```

Length of the segment (distance between begin and end).

```c
apo_point apo_line_mid(apo_line l);
```

Midpoint of the segment.

```c
apo_point apo_line_closest_point(apo_line l, apo_point p, int limited);
```

Point on the line closest to `p`.  When `limited` is non-zero the result is
clamped to the segment; when zero the infinite line is used.

```c
double apo_line_dist_to_point(apo_line l, apo_point p, int limited);
```

Shortest distance from the line to `p`.  The `limited` parameter works the
same as for `apo_line_closest_point()`.

---

## Circle Functions

### Construction

```c
apo_circle apo_circle_make(double cx, double cy, double r);
```

Construct a circle from center coordinates and radius.

```c
apo_circle apo_circle_make_cr(apo_point center, double r);
```

Construct a circle from a center point and radius.

```c
apo_circle apo_circle_make_from_3_points(apo_point p1, apo_point p2, apo_point p3);
```

Circumcircle of three points.  Returns a circle with an invalid center if the
three points are collinear (no circumcircle exists).

```c
apo_circle apo_circle_make_from_2_points(apo_point p1, apo_point p2);
```

Circle with `p1` and `p2` as endpoints of a diameter.

### Predicates

```c
int apo_circle_contains_point(apo_circle c, apo_point p);
```

Non-zero when `p` lies strictly inside `c` (distance < radius).

```c
int apo_point_lies_on_circle(apo_point p, apo_circle c);
```

Non-zero when `p` lies on the boundary of `c` (distance ~= radius, within
`APO_TOLERANCE`).

---

## Utility

```c
int apo_fuzzy_eq(double a, double b);
```

Non-zero when `a` and `b` differ by less than `APO_TOLERANCE` (1e-9).
