/*
 * Copyright (c) 2023-present Merlot.Rain
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to
 * deal in the Software without restriction, including without limitation the
 * rights to use, copy, modify, merge, publish, distribute, sublicense, and/or
 * sell copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS
 * IN THE SOFTWARE.
 */

/*
 * apollonius.h — Apollonius Circle Problem Library
 *
 * Solve the Apollonius problem: find circles tangent to any three given
 * geometric objects (points, lines, or circles).
 *
 * Usage outline:
 *
 *   apo_t      *apo = apo_init();
 *   apo_point   p   = apo_point_make(3.0, 4.0);
 *   apo_circle  c   = apo_circle_make(10.0, 0.0, 5.0);
 *
 *   apo_add_point(apo, &p);
 *   apo_add_circle(apo, &c);
 *   ...
 *   if (apo_solve(apo, &sol) == APO_OK) {
 *       unsigned int n;
 *       apo_solution_get_count(sol, &n);
 *       for (i = 0; i < n; i++) {
 *           const apo_circle *rc = apo_solution_get_circle(sol, i);
 *           printf("circle: (%f, %f) r=%f\n", rc->center.x, rc->center.y, rc->radius);
 *       }
 *       apo_solution_destroy(sol);
 *   }
 *   apo_destroy(apo);
 */

#ifndef APOLLONIUS_H
#define APOLLONIUS_H

#ifdef __cplusplus
extern "C" {
#endif

/* -- export macro --------------------------------------------------------- */

/*
 * Override this before including the header when building or consuming a
 * shared library:
 *
 *   #define APO_API __declspec(dllexport)    // Windows, building
 *   #define APO_API __declspec(dllimport)    // Windows, consuming
 *   #define APO_API __attribute__((visibility("default")))  // Unix shared
 *
 * For static linking leave it undefined (defaults to empty).
 */
#ifndef APO_API
#define APO_API
#endif

/* -- error codes ---------------------------------------------------------- */

/*
 * Every function that can fail returns an apo_error_t.  APO_OK (zero) means
 * success; anything else is the reason for failure.
 */
typedef enum {
    APO_OK = 0,
    APO_ERROR_NULL_POINTER,       /* NULL passed where a pointer is required  */
    APO_ERROR_FULL,               /* problem already has three objects        */
    APO_ERROR_INSUFFICIENT,       /* fewer than three objects — cannot solve  */
    APO_ERROR_NO_SOLUTION,        /* no tangent circle exists for this input  */
    APO_ERROR_INVALID_ARGUMENT,   /* NaN, Inf, or otherwise unusable value    */
    APO_ERROR_INDEX_OUT_OF_BOUNDS /* solution index out of range              */
} apo_error_t;

/* ====================================================================== */
/*  Geometric primitives                                                  */
/* ====================================================================== */

/*
 * apo_point — a 2-D point or vector.
 *
 * The `valid` flag is non-zero for a normal point.  An invalid point
 * typically signals "no result" and can be produced by apo_point_make()
 * when given NaN or Inf coordinates.
 */
typedef struct {
    double x;
    double y;
    int valid;
} apo_point;

/* Construct a point from Cartesian or polar coordinates. */
APO_API apo_point apo_point_make(double x, double y);
APO_API apo_point apo_point_make_polar(double radius, double angle);

/* Midpoint of a and b: (a + b) / 2. */
APO_API apo_point apo_point_mid(apo_point a, apo_point b);

/*
 * Arithmetic operators.
 *
 * Functions without "_to" return a new point and leave the arguments
 * unchanged.  Functions with "_to" modify the first argument in place
 * (equivalent to +=, -=, *=, /=).
 */
APO_API apo_point apo_point_add(apo_point a, apo_point b);
APO_API apo_point apo_point_sub(apo_point a, apo_point b);
APO_API apo_point apo_point_scale(apo_point a, double s);
APO_API apo_point apo_point_div(apo_point a, double s);

APO_API void apo_point_add_to(apo_point *a, apo_point b);
APO_API void apo_point_sub_to(apo_point *a, apo_point b);
APO_API void apo_point_scale_to(apo_point *a, double s);
APO_API void apo_point_div_to(apo_point *a, double s);

/* Exact and fuzzy comparison.  apo_point_eq_fuzzy uses APO_TOLERANCE. */
APO_API int apo_point_eq(apo_point a, apo_point b);
APO_API int apo_point_eq_fuzzy(apo_point a, apo_point b);

/* Non-zero when the point was constructed with finite coordinates. */
APO_API int apo_point_is_valid(apo_point p);

/* Magnitude (length) of the vector from the origin. */
APO_API double apo_point_mag(apo_point p);

/* Angle in radians measured from the positive x-axis, range [0, 2*PI). */
APO_API double apo_point_angle(apo_point p);

/* Euclidean distance between a and b. */
APO_API double apo_point_dist(apo_point a, apo_point b);

/* Dot product (a.x * b.x + a.y * b.y) and cross product (a.x * b.y - a.y * b.x). */
APO_API double apo_point_dot(apo_point a, apo_point b);
APO_API double apo_point_cross(apo_point a, apo_point b);

/* Rotate a point around the origin (or around an arbitrary center) by `angle` radians. */
APO_API void apo_point_rotate(apo_point *p, double angle);
APO_API void apo_point_rotate_around(apo_point *p, double angle, apo_point center);

/* -- line ----------------------------------------------------------------- */

/*
 * apo_line — a directed line segment defined by two endpoints.
 *
 * Many functions accept a `limited` parameter: when non-zero the line
 * is treated as a segment bounded by begin..end; when zero it is
 * treated as an infinite line.
 */
typedef struct {
    apo_point begin;
    apo_point end;
} apo_line;

/* Construct a line from two points or from four coordinates. */
APO_API apo_line apo_line_make(apo_point begin, apo_point end);
APO_API apo_line apo_line_make_xy(double x1, double y1, double x2, double y2);

/* Angle of the line in radians. */
APO_API double apo_line_angle(apo_line l);

/* Length of the segment (distance between begin and end). */
APO_API double apo_line_len(apo_line l);

/* Midpoint of the segment. */
APO_API apo_point apo_line_mid(apo_line l);

/* Point on the line closest to p.  Respects `limited` if non-zero. */
APO_API apo_point apo_line_closest_point(apo_line l, apo_point p, int limited);

/* Shortest distance from the line to p.  Respects `limited` if non-zero. */
APO_API double apo_line_dist_to_point(apo_line l, apo_point p, int limited);

/* -- circle --------------------------------------------------------------- */

/*
 * apo_circle — a circle defined by its center point and radius.
 */
typedef struct {
    apo_point center;
    double radius;
} apo_circle;

/* Construct a circle from center coordinates, a center point, or from
   two or three points on the circumference. */
APO_API apo_circle apo_circle_make(double cx, double cy, double r);
APO_API apo_circle apo_circle_make_cr(apo_point center, double r);
APO_API apo_circle apo_circle_make_from_3_points(apo_point p1, apo_point p2, apo_point p3);
APO_API apo_circle apo_circle_make_from_2_points(apo_point p1, apo_point p2);

/* Non-zero when p lies strictly inside the circle (distance < radius). */
APO_API int apo_circle_contains_point(apo_circle c, apo_point p);

/* Non-zero when p lies on the circle boundary (distance ~= radius). */
APO_API int apo_point_lies_on_circle(apo_point p, apo_circle c);

/* -- utility -------------------------------------------------------------- */

/* Non-zero when a and b differ by less than APO_TOLERANCE (1e-9). */
APO_API int apo_fuzzy_eq(double a, double b);

/* ====================================================================== */
/*  Problem instance and solver                                           */
/* ====================================================================== */

/*
 * Opaque types.  apo_t holds up to three geometric objects; apo_solution_t
 * holds the result circles after a successful solve.
 */
typedef struct apo_object apo_t;
typedef struct apo_solution apo_solution_t;

/*
 * Create a new problem instance.  Returns NULL on memory allocation failure.
 * Must be freed with apo_destroy().
 */
APO_API apo_t *apo_init(void);

/* Free a problem instance and all associated resources. */
APO_API void apo_destroy(apo_t *apo);

/*
 * Remove all objects from the problem so it can be reused for a new
 * set of inputs.  Returns APO_ERROR_NULL_POINTER if apo is NULL.
 */
APO_API apo_error_t apo_clear(apo_t *apo);

/*
 * Add one geometric object to the problem.  Exactly three objects must
 * be added before calling apo_solve().
 *
 * Returns APO_ERROR_NULL_POINTER, APO_ERROR_FULL, or APO_ERROR_INVALID_ARGUMENT.
 */
APO_API apo_error_t apo_add_point(apo_t *apo, const apo_point *p);
APO_API apo_error_t apo_add_line(apo_t *apo, const apo_line *l);
APO_API apo_error_t apo_add_circle(apo_t *apo, const apo_circle *c);

/* Number of objects currently in the problem (0..3). */
APO_API unsigned int apo_get_count(const apo_t *apo);

/*
 * Solve the Apollonius problem.  On success (APO_OK) *solution is set
 * to a new apo_solution_t that must be freed with apo_solution_destroy().
 *
 * Returns:
 *   APO_OK                  — at least one tangent circle found
 *   APO_ERROR_NULL_POINTER   — apo or solution is NULL
 *   APO_ERROR_INSUFFICIENT   — fewer than three objects were added
 *   APO_ERROR_NO_SOLUTION    — no tangent circle exists for the given inputs
 */
APO_API apo_error_t apo_solve(const apo_t *apo, apo_solution_t **solution);

/* Free a solution returned by apo_solve().  Safe to call with NULL. */
APO_API void apo_solution_destroy(apo_solution_t *solution);

/*
 * Number of circles in the solution.  *count is set to 0 when the
 * solution is empty (which should not happen on a successful solve).
 */
APO_API apo_error_t apo_solution_get_count(const apo_solution_t *solution, unsigned int *count);

/*
 * Return a pointer to the idx-th circle (0-based).  The returned pointer
 * is valid until apo_solution_destroy() is called.  Returns NULL if
 * solution is NULL or idx is out of bounds.
 */
APO_API const apo_circle *apo_solution_get_circle(const apo_solution_t *solution, unsigned int idx);

/* Library version string, e.g. "1.0.0". */
APO_API const char *apo_version(void);

#ifdef __cplusplus
}
#endif

#endif /* APOLLONIUS_H */
