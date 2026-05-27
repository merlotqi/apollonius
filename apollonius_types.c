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

#include "apollonius_internal.h"

/* ------------------------------------------------------------------------- */
/*  internal helpers                                                         */
/* ------------------------------------------------------------------------- */

/* C89-compatible NaN generation (IEEE 754: 0.0/0.0) */
static double apo_nan(void)
{
    double zero = 0.0;
    return zero / zero;
}

/* C89-compatible finite check (NaN fails x != x; Inf fails x*2 == x) */
static int apo_is_finite(double x)
{
    if (x != x) return 0;
    if (x != 0.0 && x * 2.0 == x) return 0;
    return 1;
}

/* ------------------------------------------------------------------------- */
/*  utilities                                                                */
/* ------------------------------------------------------------------------- */

int apo_fuzzy_eq(double a, double b)
{
    return fabs(a - b) < APO_TOLERANCE;
}

double apo_angle_diff(double a1, double a2)
{
    double ret;

    if (a1 >= a2)
    {
        a2 += 2.0 * M_PI;
    }
    ret = a2 - a1;

    if (ret >= 2.0 * M_PI)
    {
        ret = 0.0;
    }

    return ret;
}

int apo_line_contains_point(apo_line l, apo_point p, int limited)
{
    double d;
    apo_point v;

    d = 0.0;
    v = apo_line_vector_to(l, p, limited);
    if (v.valid)
    {
        d = apo_point_mag(v);
    }
    return d < APO_TOLERANCE;
}

/* ------------------------------------------------------------------------- */
/*  static helpers for unique points                                         */
/* ------------------------------------------------------------------------- */

static int find_first_fuzzy(apo_point *vecs, int n, apo_point v)
{
    int i;
    for (i = 0; i < n; i++)
    {
        if (apo_point_eq_fuzzy(vecs[i], v))
        {
            return i;
        }
    }
    return -1;
}

int apo_point_get_unique(apo_point *vecs, int n, apo_point *out)
{
    int i;
    int count = 0;
    for (i = 0; i < n; i++)
    {
        if (find_first_fuzzy(out, count, vecs[i]) == -1)
        {
            out[count] = vecs[i];
            count++;
        }
    }
    return count;
}

/* ------------------------------------------------------------------------- */
/*  apo_point                                                                */
/* ------------------------------------------------------------------------- */

apo_point apo_point_make(double x, double y)
{
    apo_point p;
    p.x = fabs(x) < APO_TOLERANCE ? 0.0 : x;
    p.y = fabs(y) < APO_TOLERANCE ? 0.0 : y;
    p.valid = 1;
    return p;
}

apo_point apo_point_make_polar(double radius, double angle)
{
    apo_point p;
    p.x = radius * cos(angle);
    p.y = radius * sin(angle);
    p.x = fabs(p.x) < APO_TOLERANCE ? 0.0 : p.x;
    p.y = fabs(p.y) < APO_TOLERANCE ? 0.0 : p.y;
    p.valid = apo_is_finite(radius) && apo_is_finite(angle);
    return p;
}

apo_point apo_point_invalid(void)
{
    apo_point p;
    p.x = 0.0;
    p.y = 0.0;
    p.valid = 0;
    return p;
}

apo_point apo_point_undefined(void)
{
    apo_point p;
    p.x = apo_nan();
    p.y = apo_nan();
    p.valid = 0;
    return p;
}

void apo_point_set(apo_point *p, double x, double y)
{
    p->x = fabs(x) < APO_TOLERANCE ? 0.0 : x;
    p->y = fabs(y) < APO_TOLERANCE ? 0.0 : y;
    p->valid = 1;
}

void apo_point_set_polar(apo_point *p, double radius, double angle)
{
    double c, s;
    c = cos(angle);
    s = sin(angle);
    p->x = radius * c;
    p->y = radius * s;
    p->x = fabs(p->x) < APO_TOLERANCE ? 0.0 : p->x;
    p->y = fabs(p->y) < APO_TOLERANCE ? 0.0 : p->y;
    p->valid = apo_is_finite(radius) && apo_is_finite(angle);
}

void apo_point_set_angle(apo_point *p, double a)
{
    double m;
    m = apo_point_mag(*p);
    apo_point_set_polar(p, m, a);
}

void apo_point_set_mag(apo_point *p, double m)
{
    double a;
    a = apo_point_angle(*p);
    apo_point_set_polar(p, m, a);
}

apo_point apo_point_add(apo_point a, apo_point b)
{
    apo_point p;
    p.x = a.x + b.x;
    p.y = a.y + b.y;
    p.valid = a.valid && b.valid;
    return p;
}

apo_point apo_point_sub(apo_point a, apo_point b)
{
    apo_point p;
    p.x = a.x - b.x;
    p.y = a.y - b.y;
    p.valid = a.valid && b.valid;
    return p;
}

apo_point apo_point_scale(apo_point a, double s)
{
    apo_point p;
    p.x = a.x * s;
    p.y = a.y * s;
    p.valid = a.valid;
    return p;
}

apo_point apo_point_div(apo_point a, double s)
{
    apo_point p;
    p.x = a.x / s;
    p.y = a.y / s;
    p.valid = a.valid;
    return p;
}

apo_point apo_point_mid(apo_point a, apo_point b)
{
    return apo_point_div(apo_point_add(a, b), 2.0);
}

void apo_point_add_to(apo_point *a, apo_point b)
{
    a->x += b.x;
    a->y += b.y;
    a->valid = a->valid && b.valid;
}

void apo_point_sub_to(apo_point *a, apo_point b)
{
    a->x -= b.x;
    a->y -= b.y;
    a->valid = a->valid && b.valid;
}

void apo_point_scale_to(apo_point *a, double s)
{
    a->x *= s;
    a->y *= s;
}

void apo_point_div_to(apo_point *a, double s)
{
    a->x /= s;
    a->y /= s;
}

int apo_point_eq(apo_point a, apo_point b)
{
    if (a.valid && b.valid)
    {
        return a.x == b.x && a.y == b.y;
    }
    else if (!a.valid && !b.valid)
    {
        return 1;
    }
    return 0;
}

int apo_point_eq_fuzzy(apo_point a, apo_point b)
{
    return apo_fuzzy_eq(a.x, b.x) && apo_fuzzy_eq(a.y, b.y);
}

int apo_point_is_valid(apo_point p)
{
    return p.valid;
}

double apo_point_mag(apo_point p)
{
    if (!p.valid)
    {
        return apo_nan();
    }
    return sqrt(p.x * p.x + p.y * p.y);
}

double apo_point_angle(apo_point p)
{
    double ret;
    double m;
    double dp;
    double unit_x;

    ret = 0.0;
    m = apo_point_mag(p);

    if (m > 1.0e-6)
    {
        unit_x = 1.0;
        dp = apo_point_dot(p, apo_point_make(unit_x, 0.0));
        if (dp / m >= 1.0)
        {
            ret = 0.0;
        }
        else if (dp / m < -1.0)
        {
            ret = M_PI;
        }
        else
        {
            ret = acos(dp / m);
        }
        if (p.y < 0.0)
        {
            ret = 2.0 * M_PI - ret;
        }
    }
    return ret;
}

double apo_point_angle_to(apo_point a, apo_point b)
{
    apo_point d;
    if (!a.valid || !b.valid)
    {
        return apo_nan();
    }
    d = apo_point_sub(b, a);
    return apo_point_angle(d);
}

double apo_point_dist(apo_point a, apo_point b)
{
    apo_point d;
    if (!a.valid || !b.valid)
    {
        return apo_nan();
    }
    d = apo_point_sub(a, b);
    return apo_point_mag(d);
}

double apo_point_dot(apo_point a, apo_point b)
{
    return a.x * b.x + a.y * b.y;
}

double apo_point_cross(apo_point a, apo_point b)
{
    return a.x * b.y - a.y * b.x;
}

void apo_point_rotate(apo_point *p, double angle)
{
    double r, a;
    if (!p->valid)
    {
        return;
    }
    r = apo_point_mag(*p);
    a = apo_point_angle(*p) + angle;
    p->x = cos(a) * r;
    p->y = sin(a) * r;
    p->x = fabs(p->x) < APO_TOLERANCE ? 0.0 : p->x;
    p->y = fabs(p->y) < APO_TOLERANCE ? 0.0 : p->y;
}

void apo_point_rotate_around(apo_point *p, double angle, apo_point center)
{
    apo_point d;
    d = apo_point_sub(*p, center);
    apo_point_rotate(&d, angle);
    p->x = center.x + d.x;
    p->y = center.y + d.y;
}

/* ------------------------------------------------------------------------- */
/*  apo_line                                                                  */
/* ------------------------------------------------------------------------- */

apo_line apo_line_make(apo_point begin, apo_point end)
{
    apo_line l;
    l.begin = begin;
    l.end = end;
    return l;
}

apo_line apo_line_make_xy(double x1, double y1, double x2, double y2)
{
    apo_line l;
    l.begin = apo_point_make(x1, y1);
    l.end = apo_point_make(x2, y2);
    return l;
}

apo_line apo_line_make_polar(apo_point begin, double angle, double distance)
{
    apo_line l;
    l.begin = begin;
    l.end = apo_point_add(begin, apo_point_make_polar(distance, angle));
    return l;
}

apo_line apo_line_undefined(void)
{
    apo_line l;
    l.begin = apo_point_undefined();
    l.end = apo_point_undefined();
    return l;
}

double apo_line_angle(apo_line l)
{
    return apo_point_angle_to(l.begin, l.end);
}

double apo_line_len(apo_line l)
{
    return apo_point_dist(l.begin, l.end);
}

void apo_line_set_len(apo_line *l, double len, int from_start)
{
    double a;
    a = apo_line_angle(*l);
    if (from_start)
    {
        l->end = apo_point_add(l->begin, apo_point_make_polar(len, a));
    }
    else
    {
        l->begin = apo_point_sub(l->end, apo_point_make_polar(len, a));
    }
}

apo_point apo_line_mid(apo_line l)
{
    return apo_point_mid(l.begin, l.end);
}

apo_point apo_line_closest_point(apo_line l, apo_point p, int limited)
{
    apo_point dv;
    dv = apo_line_vector_to(l, p, limited);
    if (!dv.valid)
    {
        return apo_point_invalid();
    }
    return apo_point_sub(p, dv);
}

double apo_line_dist_to_point(apo_line l, apo_point p, int limited)
{
    apo_point v;
    v = apo_line_vector_to(l, p, limited);
    if (v.valid)
    {
        return apo_point_mag(v);
    }
    return apo_nan();
}

apo_point apo_line_vector_to(apo_line l, apo_point p, int limited)
{
    apo_point ae, ap, closest;
    double b, mag_ae, mag_ap;

    ae = apo_point_sub(l.end, l.begin);
    ap = apo_point_sub(p, l.begin);

    mag_ae = apo_point_mag(ae);
    mag_ap = apo_point_mag(ap);

    if (mag_ae < 1.0e-6)
    {
        return apo_point_invalid();
    }
    if (mag_ap < 1.0e-6)
    {
        return apo_point_invalid();
    }

    b = apo_point_dot(ap, ae) / apo_point_dot(ae, ae);

    if (limited && (b < 0.0 || b > 1.0))
    {
        double d1, d2;
        d1 = apo_point_dist(l.begin, p);
        d2 = apo_point_dist(l.end, p);
        if (d1 > d2)
        {
            return l.end;
        }
        else
        {
            return l.begin;
        }
    }

    closest = apo_point_add(l.begin, apo_point_scale(ae, b));
    return apo_point_sub(p, closest);
}

apo_side apo_line_side_of_point(apo_line l, apo_point p)
{
    double entityAngle, angleToCoord, angleDiff;
    entityAngle = apo_line_angle(l);
    angleToCoord = apo_point_angle_to(l.begin, p);
    angleDiff = apo_angle_diff(entityAngle, angleToCoord);
    if (angleDiff < M_PI)
    {
        return APO_SIDE_LEFT;
    }
    else
    {
        return APO_SIDE_RIGHT;
    }
}

void apo_line_reverse(apo_line *l)
{
    apo_point tmp;
    tmp = l->begin;
    l->begin = l->end;
    l->end = tmp;
}

int apo_line_move_to(apo_line *l, apo_point dest)
{
    apo_point offset;
    offset = apo_point_sub(dest, l->begin);
    return apo_line_move_by(l, offset);
}

int apo_line_move_by(apo_line *l, apo_point offset)
{
    if (!offset.valid || apo_point_mag(offset) < APO_TOLERANCE)
    {
        return 0;
    }
    apo_point_add_to(&l->begin, offset);
    apo_point_add_to(&l->end, offset);
    return 1;
}

int apo_line_rotate(apo_line *l, double angle, apo_point center)
{
    apo_point_rotate_around(&l->begin, angle, center);
    apo_point_rotate_around(&l->end, angle, center);
    return 1;
}

void apo_line_offset(apo_line l, double distance, apo_side side,
                     apo_line *out1, apo_line *out2, int *n)
{
    double a;

    *n = 0;

    if (side == APO_SIDE_LEFT || side == APO_SIDE_BOTH)
    {
        apo_point offset;
        a = apo_point_angle_to(l.begin, l.end) + M_PI / 2.0;
        offset = apo_point_make_polar(distance, a);
        *out1 = l;
        apo_point_add_to(&out1->begin, offset);
        apo_point_add_to(&out1->end, offset);
        *n = 1;
    }

    if (side == APO_SIDE_BOTH)
    {
        apo_point offset;
        a = apo_point_angle_to(l.end, l.begin) + M_PI / 2.0;
        offset = apo_point_make_polar(distance, a);
        *out2 = l;
        apo_point_add_to(&out2->begin, offset);
        apo_point_add_to(&out2->end, offset);
        *n = 2;
    }
    else if (side == APO_SIDE_RIGHT)
    {
        apo_point offset;
        a = apo_point_angle_to(l.end, l.begin) + M_PI / 2.0;
        offset = apo_point_make_polar(distance, a);
        *out1 = l;
        apo_point_add_to(&out1->begin, offset);
        apo_point_add_to(&out1->end, offset);
        *n = 1;
    }
}

/* ------------------------------------------------------------------------- */
/*  apo_circle                                                               */
/* ------------------------------------------------------------------------- */

apo_circle apo_circle_make(double cx, double cy, double r)
{
    apo_circle c;
    c.center = apo_point_make(cx, cy);
    c.radius = r;
    return c;
}

apo_circle apo_circle_make_cr(apo_point center, double r)
{
    apo_circle c;
    c.center = center;
    c.radius = r;
    return c;
}

apo_circle apo_circle_make_from_3_points(apo_point p1, apo_point p2,
                                          apo_point p3)
{
    apo_point mp1, mp2, dir1, dir2, center;
    apo_line midLine1, midLine2;
    double a1, a2, radius;
    apo_point ips[2];
    int n;

    mp1 = apo_point_mid(p1, p2);
    a1 = apo_point_angle_to(p1, p2) + M_PI / 2.0;
    dir1 = apo_point_make_polar(1.0, a1);

    mp2 = apo_point_mid(p2, p3);
    a2 = apo_point_angle_to(p2, p3) + M_PI / 2.0;
    dir2 = apo_point_make_polar(1.0, a2);

    midLine1 = apo_line_make(mp1, apo_point_add(mp1, dir1));
    midLine2 = apo_line_make(mp2, apo_point_add(mp2, dir2));

    n = 0;
    apo_intersect_lines(midLine1, midLine2, 0, ips, &n);
    if (n != 1)
    {
        apo_circle fail;
        fail.center = apo_point_invalid();
        fail.radius = 0.0;
        return fail;
    }

    center = ips[0];
    radius = apo_point_dist(center, p3);
    return apo_circle_make_cr(center, radius);
}

apo_circle apo_circle_make_from_2_points(apo_point p1, apo_point p2)
{
    apo_point center;
    double radius;
    center = apo_point_mid(p1, p2);
    radius = apo_point_dist(p1, p2) / 2.0;
    return apo_circle_make_cr(center, radius);
}

int apo_circle_contains_point(apo_circle c, apo_point p)
{
    return apo_point_dist(p, c.center) < c.radius;
}

int apo_point_lies_on_circle(apo_point p, apo_circle c)
{
    double d, mag;
    apo_point v, vt;

    v = apo_point_sub(p, c.center);
    mag = apo_point_mag(v);

    if (mag < APO_TOLERANCE)
    {
        return 0;
    }

    vt = apo_point_make_polar(mag - c.radius, apo_point_angle(v));
    if (vt.valid)
    {
        d = apo_point_mag(vt);
    }
    else
    {
        d = 0.0;
    }

    return d < APO_TOLERANCE;
}

/* ------------------------------------------------------------------------- */
/*  apo_shape                                                                */
/* ------------------------------------------------------------------------- */

apo_shape apo_shape_make_null(void)
{
    apo_shape s;
    s.type = APO_SHAPE_NULL;
    return s;
}

apo_shape apo_shape_make_point(apo_point p)
{
    apo_shape s;
    s.type = APO_SHAPE_POINT;
    s.point = p;
    return s;
}

apo_shape apo_shape_make_line(apo_line l)
{
    apo_shape s;
    s.type = APO_SHAPE_LINE;
    s.line = l;
    return s;
}

apo_shape apo_shape_make_circle(apo_circle c)
{
    apo_shape s;
    s.type = APO_SHAPE_CIRCLE;
    s.circle = c;
    return s;
}

int apo_shape_is_point(const apo_shape *s)
{
    return s->type == APO_SHAPE_POINT;
}

int apo_shape_is_line(const apo_shape *s)
{
    return s->type == APO_SHAPE_LINE;
}

int apo_shape_is_circle(const apo_shape *s)
{
    return s->type == APO_SHAPE_CIRCLE;
}

/* ------------------------------------------------------------------------- */
/*  dynamic arrays                                                           */
/* ------------------------------------------------------------------------- */

void apo_point_array_init(apo_point_array *arr)
{
    arr->data = NULL;
    arr->size = 0;
    arr->cap = 0;
}

void apo_point_array_push(apo_point_array *arr, apo_point p)
{
    if (arr->size >= arr->cap)
    {
        int new_cap;
        apo_point *new_data;

        new_cap = arr->cap == 0 ? 4 : arr->cap * 2;
        new_data = (apo_point *)realloc(arr->data,
                                        (size_t)new_cap * sizeof(apo_point));
        if (!new_data)
        {
            return;
        }
        arr->data = new_data;
        arr->cap = new_cap;
    }
    arr->data[arr->size] = p;
    arr->size++;
}

void apo_point_array_free(apo_point_array *arr)
{
    free(arr->data);
    arr->data = NULL;
    arr->size = 0;
    arr->cap = 0;
}

void apo_line_array_init(apo_line_array *arr)
{
    arr->data = NULL;
    arr->size = 0;
    arr->cap = 0;
}

void apo_line_array_push(apo_line_array *arr, apo_line l)
{
    if (arr->size >= arr->cap)
    {
        int new_cap;
        apo_line *new_data;

        new_cap = arr->cap == 0 ? 4 : arr->cap * 2;
        new_data = (apo_line *)realloc(arr->data,
                                       (size_t)new_cap * sizeof(apo_line));
        if (!new_data)
        {
            return;
        }
        arr->data = new_data;
        arr->cap = new_cap;
    }
    arr->data[arr->size] = l;
    arr->size++;
}

void apo_line_array_free(apo_line_array *arr)
{
    free(arr->data);
    arr->data = NULL;
    arr->size = 0;
    arr->cap = 0;
}

void apo_circle_array_init(apo_circle_array *arr)
{
    arr->data = NULL;
    arr->size = 0;
    arr->cap = 0;
}

void apo_circle_array_push(apo_circle_array *arr, apo_circle c)
{
    if (arr->size >= arr->cap)
    {
        int new_cap;
        apo_circle *new_data;

        new_cap = arr->cap == 0 ? 4 : arr->cap * 2;
        new_data = (apo_circle *)realloc(arr->data,
                                         (size_t)new_cap * sizeof(apo_circle));
        if (!new_data)
        {
            return;
        }
        arr->data = new_data;
        arr->cap = new_cap;
    }
    arr->data[arr->size] = c;
    arr->size++;
}

void apo_circle_array_free(apo_circle_array *arr)
{
    free(arr->data);
    arr->data = NULL;
    arr->size = 0;
    arr->cap = 0;
}

void apo_shape_array_init(apo_shape_array *arr)
{
    arr->data = NULL;
    arr->size = 0;
    arr->cap = 0;
}

void apo_shape_array_push(apo_shape_array *arr, apo_shape s)
{
    if (arr->size >= arr->cap)
    {
        int new_cap;
        apo_shape *new_data;

        new_cap = arr->cap == 0 ? 4 : arr->cap * 2;
        new_data = (apo_shape *)realloc(arr->data,
                                        (size_t)new_cap * sizeof(apo_shape));
        if (!new_data)
        {
            return;
        }
        arr->data = new_data;
        arr->cap = new_cap;
    }
    arr->data[arr->size] = s;
    arr->size++;
}

void apo_shape_array_free(apo_shape_array *arr)
{
    free(arr->data);
    arr->data = NULL;
    arr->size = 0;
    arr->cap = 0;
}

/* ------------------------------------------------------------------------- */
/*  deduplication                                                            */
/* ------------------------------------------------------------------------- */

static int circle_cmp(const void *a, const void *b)
{
    const apo_circle *ca;
    const apo_circle *cb;

    ca = (const apo_circle *)a;
    cb = (const apo_circle *)b;

    if (fabs(ca->center.x - cb->center.x) > APO_TOLERANCE)
    {
        if (ca->center.x < cb->center.x) return -1;
        return 1;
    }
    if (fabs(ca->center.y - cb->center.y) > APO_TOLERANCE)
    {
        if (ca->center.y < cb->center.y) return -1;
        return 1;
    }
    if (fabs(ca->radius - cb->radius) > APO_TOLERANCE)
    {
        if (ca->radius < cb->radius) return -1;
        return 1;
    }
    return 0;
}

int apo_dedup_circles(apo_circle *shapes, int *n)
{
    int i, j;

    if (*n <= 1)
    {
        return *n;
    }

    qsort(shapes, (size_t)*n, sizeof(apo_circle), circle_cmp);

    j = 0;
    for (i = 1; i < *n; i++)
    {
        if (apo_point_eq_fuzzy(shapes[j].center, shapes[i].center)
            && apo_fuzzy_eq(shapes[j].radius, shapes[i].radius))
        {
            /* duplicate -- skip */
        }
        else
        {
            j++;
            if (j != i)
            {
                shapes[j] = shapes[i];
            }
        }
    }
    *n = j + 1;
    return *n;
}
