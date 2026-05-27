#ifndef APOLLONIUS_INTERNAL_H
#define APOLLONIUS_INTERNAL_H

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

/* --- constants --- */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define APO_TOLERANCE 1.0e-9

/* --- enums --- */
typedef enum {
    APO_SIDE_LEFT,
    APO_SIDE_RIGHT,
    APO_SIDE_BOTH
} apo_side;

typedef enum {
    APO_SHAPE_NULL = -1,
    APO_SHAPE_POINT = 0,
    APO_SHAPE_LINE = 1,
    APO_SHAPE_CIRCLE = 2
} apo_shape_type;

/* --- point --- */
typedef struct {
    double x;
    double y;
    int valid;
} apo_point;

/* constructors */
apo_point apo_point_make(double x, double y);
apo_point apo_point_make_polar(double radius, double angle);
apo_point apo_point_invalid(void);
apo_point apo_point_undefined(void);

/* mutators */
void apo_point_set(apo_point *p, double x, double y);
void apo_point_set_polar(apo_point *p, double radius, double angle);
void apo_point_set_angle(apo_point *p, double a);
void apo_point_set_mag(apo_point *p, double m);

/* operators (return new value) */
apo_point apo_point_add(apo_point a, apo_point b);
apo_point apo_point_sub(apo_point a, apo_point b);
apo_point apo_point_scale(apo_point a, double s);
apo_point apo_point_div(apo_point a, double s);
apo_point apo_point_mid(apo_point a, apo_point b);

/* compound operators (modify in place) */
void apo_point_add_to(apo_point *a, apo_point b);
void apo_point_sub_to(apo_point *a, apo_point b);
void apo_point_scale_to(apo_point *a, double s);
void apo_point_div_to(apo_point *a, double s);

/* comparison */
int apo_point_eq(apo_point a, apo_point b);
int apo_point_eq_fuzzy(apo_point a, apo_point b);
int apo_point_is_valid(apo_point p);

/* vector ops */
double apo_point_mag(apo_point p);
double apo_point_angle(apo_point p);
double apo_point_angle_to(apo_point a, apo_point b);
double apo_point_dist(apo_point a, apo_point b);
double apo_point_dot(apo_point a, apo_point b);
double apo_point_cross(apo_point a, apo_point b);

/* rotation (mutates in place) */
void apo_point_rotate(apo_point *p, double angle);
void apo_point_rotate_around(apo_point *p, double angle, apo_point center);

/* unique (deduplicates points via fuzzy comparison, returns count) */
int apo_point_get_unique(apo_point *vecs, int n, apo_point *out);

/* --- line --- */
typedef struct {
    apo_point begin;
    apo_point end;
} apo_line;

apo_line apo_line_make(apo_point begin, apo_point end);
apo_line apo_line_make_xy(double x1, double y1, double x2, double y2);
apo_line apo_line_make_polar(apo_point begin, double angle, double distance);
apo_line apo_line_undefined(void);

double apo_line_angle(apo_line l);
double apo_line_len(apo_line l);
void apo_line_set_len(apo_line *l, double len, int from_start);
apo_point apo_line_mid(apo_line l);
apo_point apo_line_closest_point(apo_line l, apo_point p, int limited);
double apo_line_dist_to_point(apo_line l, apo_point p, int limited);
apo_point apo_line_vector_to(apo_line l, apo_point p, int limited);
apo_side apo_line_side_of_point(apo_line l, apo_point p);
void apo_line_reverse(apo_line *l);
int apo_line_move_to(apo_line *l, apo_point dest);
int apo_line_move_by(apo_line *l, apo_point offset);
int apo_line_rotate(apo_line *l, double angle, apo_point center);
void apo_line_offset(apo_line l, double distance, apo_side side, apo_line *out1, apo_line *out2, int *n);

/* --- circle --- */
typedef struct {
    apo_point center;
    double radius;
} apo_circle;

apo_circle apo_circle_make(double cx, double cy, double r);
apo_circle apo_circle_make_cr(apo_point center, double r);
apo_circle apo_circle_make_from_3_points(apo_point p1, apo_point p2, apo_point p3);
apo_circle apo_circle_make_from_2_points(apo_point p1, apo_point p2);

int apo_circle_contains_point(apo_circle c, apo_point p);
int apo_point_lies_on_circle(apo_point p, apo_circle c);

/* --- shape (tagged union) --- */
typedef struct {
    int type;  /* APO_SHAPE_NULL / POINT / LINE / CIRCLE */
    union {
        apo_point point;
        apo_line line;
        apo_circle circle;
    };
} apo_shape;

apo_shape apo_shape_make_null(void);
apo_shape apo_shape_make_point(apo_point p);
apo_shape apo_shape_make_line(apo_line l);
apo_shape apo_shape_make_circle(apo_circle c);

int apo_shape_is_point(const apo_shape *s);
int apo_shape_is_line(const apo_shape *s);
int apo_shape_is_circle(const apo_shape *s);

/* --- dynamic arrays --- */
typedef struct {
    apo_point *data;
    int size;
    int cap;
} apo_point_array;

typedef struct {
    apo_line *data;
    int size;
    int cap;
} apo_line_array;

typedef struct {
    apo_circle *data;
    int size;
    int cap;
} apo_circle_array;

typedef struct {
    apo_shape *data;
    int size;
    int cap;
} apo_shape_array;

void apo_point_array_init(apo_point_array *arr);
void apo_point_array_push(apo_point_array *arr, apo_point p);
void apo_point_array_free(apo_point_array *arr);

void apo_line_array_init(apo_line_array *arr);
void apo_line_array_push(apo_line_array *arr, apo_line l);
void apo_line_array_free(apo_line_array *arr);

void apo_circle_array_init(apo_circle_array *arr);
void apo_circle_array_push(apo_circle_array *arr, apo_circle c);
void apo_circle_array_free(apo_circle_array *arr);

void apo_shape_array_init(apo_shape_array *arr);
void apo_shape_array_push(apo_shape_array *arr, apo_shape s);
void apo_shape_array_free(apo_shape_array *arr);

/* --- utilities --- */
int apo_fuzzy_eq(double a, double b);
double apo_angle_diff(double a1, double a2);
int apo_line_contains_point(apo_line l, apo_point p, int limited);

/* --- geometry: intersections --- */
int apo_intersect_circles(apo_circle c1, apo_circle c2, int limited, apo_point *out, int *n);
int apo_intersect_lines(apo_line l1, apo_line l2, int limited, apo_point *out, int *n);
int apo_intersect_line_circle(apo_line l, apo_circle c, int limited, apo_point *out, int *n);
int apo_is_intersecting_lines(apo_line l1, apo_line l2, int limited);

/* --- geometry: inversion --- */
int apo_invert_shape(apo_shape shp, apo_shape inv_circle, apo_shape *out);

/* --- geometry: tangents --- */
int apo_tangents_circle_point(apo_circle c, apo_point p, apo_line *out, int *n);
int apo_tangents_all(apo_shape s1, apo_shape s2, apo_line *out, int *n);

/* --- geometry: bisectors --- */
int apo_angle_bisectors(apo_line l1, apo_line l2, apo_line *out, int *n);

/* --- geometry: homothetic centers & similarity axes --- */
void apo_homothetic_centers(apo_circle c1, apo_circle c2, apo_point *ext, apo_point *intr);
int apo_similarity_axes(apo_circle c1, apo_circle c2, apo_circle c3, apo_line *out, int *n);

/* --- geometry: radical axis & power center --- */
apo_point apo_power_center(apo_circle c1, apo_circle c2, apo_circle c3);

/* --- geometry: pole --- */
apo_point apo_pole(apo_circle c, apo_line polar);

/* --- geometry: common intersection --- */
apo_point apo_common_intersection_3_circles(apo_circle c1, apo_circle c2, apo_circle c3);

/* --- solvers --- */
int apo_solve_shapes(apo_shape s1, apo_shape s2, apo_shape s3, apo_circle *solutions, int *n);

/* individual solvers (internal use) */
int apo_solve_ppp(apo_point p1, apo_point p2, apo_point p3, apo_circle *out, int *n);
int apo_solve_ppl(apo_point p1, apo_point p2, apo_line l, apo_circle *out, int *n);
int apo_solve_ppc(apo_point p1, apo_point p2, apo_circle c, apo_circle *out, int *n);
int apo_solve_pll(apo_point p, apo_line l1, apo_line l2, apo_circle *out, int *n);
int apo_solve_plc(apo_point p, apo_line l, apo_circle c, apo_circle *out, int *n);
int apo_solve_pcc(apo_point p, apo_circle c1, apo_circle c2, apo_circle *out, int *n);
int apo_solve_lll(apo_line l1, apo_line l2, apo_line l3, apo_circle *out, int *n);
int apo_solve_llc(apo_line l1, apo_line l2, apo_circle c, apo_circle *out, int *n);
int apo_solve_lcc(apo_line l, apo_circle c1, apo_circle c2, apo_circle *out, int *n);
int apo_solve_ccc(apo_circle c1, apo_circle c2, apo_circle c3, apo_circle *out, int *n);

/* --- deduplication --- */
int apo_dedup_circles(apo_circle *shapes, int *n);

#ifdef __cplusplus
}
#endif

#endif /* APOLLONIUS_INTERNAL_H */
