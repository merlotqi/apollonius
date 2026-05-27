/**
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

#ifndef APOLLONIUS_H
#define APOLLONIUS_H

#ifdef __cplusplus
extern "C" {
#endif

/* -- export macro ---------------------------------------------------- */

#ifndef APO_API
#define APO_API
#endif

/* -- error codes ----------------------------------------------------- */

typedef enum {
    APO_OK = 0,
    APO_ERROR_NULL_POINTER,
    APO_ERROR_FULL,
    APO_ERROR_INSUFFICIENT,
    APO_ERROR_NO_SOLUTION,
    APO_ERROR_INVALID_ARGUMENT,
    APO_ERROR_INDEX_OUT_OF_BOUNDS
} apo_error_t;

/* -- point ----------------------------------------------------------- */

typedef struct {
    double x;
    double y;
    int    valid;
} apo_point;

APO_API apo_point  apo_point_make(double x, double y);
APO_API apo_point  apo_point_make_polar(double radius, double angle);
APO_API apo_point  apo_point_mid(apo_point a, apo_point b);

APO_API apo_point  apo_point_add(apo_point a, apo_point b);
APO_API apo_point  apo_point_sub(apo_point a, apo_point b);
APO_API apo_point  apo_point_scale(apo_point a, double s);
APO_API apo_point  apo_point_div(apo_point a, double s);
APO_API void       apo_point_add_to(apo_point *a, apo_point b);
APO_API void       apo_point_sub_to(apo_point *a, apo_point b);
APO_API void       apo_point_scale_to(apo_point *a, double s);
APO_API void       apo_point_div_to(apo_point *a, double s);

APO_API int        apo_point_eq(apo_point a, apo_point b);
APO_API int        apo_point_eq_fuzzy(apo_point a, apo_point b);
APO_API int        apo_point_is_valid(apo_point p);

APO_API double     apo_point_mag(apo_point p);
APO_API double     apo_point_angle(apo_point p);
APO_API double     apo_point_dist(apo_point a, apo_point b);
APO_API double     apo_point_dot(apo_point a, apo_point b);
APO_API double     apo_point_cross(apo_point a, apo_point b);

APO_API void       apo_point_rotate(apo_point *p, double angle);
APO_API void       apo_point_rotate_around(apo_point *p, double angle, apo_point center);

/* -- line ------------------------------------------------------------ */

typedef struct {
    apo_point begin;
    apo_point end;
} apo_line;

APO_API apo_line   apo_line_make(apo_point begin, apo_point end);
APO_API apo_line   apo_line_make_xy(double x1, double y1, double x2, double y2);

APO_API double     apo_line_angle(apo_line l);
APO_API double     apo_line_len(apo_line l);
APO_API apo_point  apo_line_mid(apo_line l);
APO_API apo_point  apo_line_closest_point(apo_line l, apo_point p, int limited);
APO_API double     apo_line_dist_to_point(apo_line l, apo_point p, int limited);

/* -- circle ---------------------------------------------------------- */

typedef struct {
    apo_point center;
    double    radius;
} apo_circle;

APO_API apo_circle apo_circle_make(double cx, double cy, double r);
APO_API apo_circle apo_circle_make_cr(apo_point center, double r);
APO_API apo_circle apo_circle_make_from_3_points(apo_point p1, apo_point p2, apo_point p3);
APO_API apo_circle apo_circle_make_from_2_points(apo_point p1, apo_point p2);

APO_API int        apo_circle_contains_point(apo_circle c, apo_point p);
APO_API int        apo_point_lies_on_circle(apo_point p, apo_circle c);

/* -- utility --------------------------------------------------------- */

APO_API int        apo_fuzzy_eq(double a, double b);

/* -- problem instance ------------------------------------------------- */

typedef struct apo_object apo_t;
typedef struct apo_solution apo_solution_t;

APO_API apo_t          *apo_init(void);
APO_API void            apo_destroy(apo_t *apo);
APO_API apo_error_t     apo_clear(apo_t *apo);

APO_API apo_error_t     apo_add_point(apo_t *apo, const apo_point *p);
APO_API apo_error_t     apo_add_line(apo_t *apo, const apo_line *l);
APO_API apo_error_t     apo_add_circle(apo_t *apo, const apo_circle *c);
APO_API unsigned int    apo_get_count(const apo_t *apo);

APO_API apo_error_t     apo_solve(const apo_t *apo, apo_solution_t **solution);
APO_API void            apo_solution_destroy(apo_solution_t *solution);
APO_API apo_error_t     apo_solution_get_count(const apo_solution_t *solution,
                                               unsigned int *count);
APO_API const apo_circle *apo_solution_get_circle(const apo_solution_t *solution,
                                                   unsigned int idx);

APO_API const char     *apo_version(void);

#ifdef __cplusplus
}
#endif

#endif /* APOLLONIUS_H */
