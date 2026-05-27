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
/*  static helpers                                                           */
/* ------------------------------------------------------------------------- */

/* check whether a point is the NaN-undefined singleton */
static int apo_point_is_undefined(apo_point p)
{
    return !p.valid && (p.x != p.x) && (p.y != p.y);
}

/* ------------------------------------------------------------------------- */
/*  1. apo_intersect_circles                                                 */
/* ------------------------------------------------------------------------- */

int apo_intersect_circles(apo_circle c1, apo_circle c2, int limited,
                          apo_point *out, int *n)
{
    double r1, r2, u_mag, tol, s, term, t1, t2;
    apo_point u, v, sol1, sol2;
    apo_circle tmp;

    (void)limited;

    *n = 0;

    r1 = c1.radius;
    r2 = c2.radius;

    /* ensure c1 is the larger (or equal) circle */
    if (r1 < r2)
    {
        tmp = c1;
        c1  = c2;
        c2  = tmp;
        r1  = c1.radius;
        r2  = c2.radius;
    }

    u = apo_point_sub(c2.center, c1.center);
    u_mag = apo_point_mag(u);

    /* concentric circles */
    if (u_mag < APO_TOLERANCE)
    {
        return 0;
    }

    tol = (r1 + r2) / 200000.0;

    /* circles (almost) touch externally or internally */
    if (fabs(u_mag - (r1 + r2)) < tol || fabs(u_mag - fabs(r1 - r2)) < tol)
    {
        apo_point_set_mag(&u, r1);
        out[0] = apo_point_add(c1.center, u);
        *n = 1;
        return 1;
    }

    v = apo_point_make(u.y, -u.x);

    s = 0.5 * (((r1 * r1 - r2 * r2) / (u_mag * u_mag)) + 1.0);

    term = (r1 * r1) / (u_mag * u_mag) - s * s;

    /* no intersection */
    if (term < 0.0)
    {
        return 0;
    }

    t1 = sqrt(term);
    t2 = -sqrt(term);

    sol1 = apo_point_add(apo_point_add(c1.center, apo_point_scale(u, s)),
                         apo_point_scale(v, t1));
    sol2 = apo_point_add(apo_point_add(c1.center, apo_point_scale(u, s)),
                         apo_point_scale(v, t2));

    if (fabs(sol1.x - sol2.x) < tol && fabs(sol1.y - sol2.y) < tol)
    {
        out[0] = sol1;
        *n = 1;
    }
    else
    {
        out[0] = sol1;
        out[1] = sol2;
        *n = 2;
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  2. apo_intersect_lines                                                   */
/* ------------------------------------------------------------------------- */

int apo_intersect_lines(apo_line l1, apo_line l2, int limited,
                        apo_point *out, int *n)
{
    double a1, b1, c1, a2, b2, c2, det;
    apo_point v;

    *n = 0;

    a1 = l1.end.y - l1.begin.y;
    b1 = l1.begin.x - l1.end.x;
    c1 = a1 * l1.begin.x + b1 * l1.begin.y;

    a2 = l2.end.y - l2.begin.y;
    b2 = l2.begin.x - l2.end.x;
    c2 = a2 * l2.begin.x + b2 * l2.begin.y;

    det = a1 * b2 - a2 * b1;

    if (fabs(det) < 1.0e-6)
    {
        return 0;
    }

    v = apo_point_make((b2 * c1 - b1 * c2) / det,
                       (a1 * c2 - a2 * c1) / det);

    if (!limited ||
        (apo_line_contains_point(l1, v, 1) &&
         apo_line_contains_point(l2, v, 1)))
    {
        out[0] = v;
        *n = 1;
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  3. apo_intersect_line_circle                                             */
/* ------------------------------------------------------------------------- */

int apo_intersect_line_circle(apo_line l, apo_circle c, int limited,
                              apo_point *out, int *n)
{
    apo_point v_line_center, p, d, delta, sol1, sol2;
    double dist, term, t1, t2, dot_d_delta;
    int tangent;
    double mag_d_sq;

    *n = 0;

    v_line_center = apo_line_vector_to(l, c.center, 0);
    dist = apo_point_mag(v_line_center);

    /* tangent case: line just touches circle */
    if (apo_fuzzy_eq(dist, c.radius))
    {
        sol1 = apo_point_sub(c.center, v_line_center);
        if (!limited || apo_line_contains_point(l, sol1, 1))
        {
            out[0] = sol1;
            *n = 1;
        }
        return *n;
    }

    p = l.begin;
    d = apo_point_sub(l.end, l.begin);

    if (apo_point_mag(d) < 1.0e-6)
    {
        return 0;
    }

    delta = apo_point_sub(p, c.center);

    dot_d_delta = apo_point_dot(d, delta);
    mag_d_sq = apo_point_mag(d);
    mag_d_sq = mag_d_sq * mag_d_sq;

    term = dot_d_delta * dot_d_delta
           - mag_d_sq * (apo_point_mag(delta) * apo_point_mag(delta)
                         - c.radius * c.radius);

    /* no intersection */
    if (term < 0.0)
    {
        return 0;
    }

    t1 = (-dot_d_delta + sqrt(term)) / mag_d_sq;
    tangent = 0;

    if (fabs(term) < APO_TOLERANCE)
    {
        t2 = t1;
        tangent = 1;
    }
    else
    {
        t2 = (-dot_d_delta - sqrt(term)) / mag_d_sq;
    }

    sol1 = apo_point_add(p, apo_point_scale(d, t1));

    if (!tangent)
    {
        sol2 = apo_point_add(p, apo_point_scale(d, t2));
    }
    else
    {
        sol2 = apo_point_invalid();
    }

    if (!limited || apo_line_contains_point(l, sol1, 1))
    {
        out[*n] = sol1;
        *n += 1;
    }
    if (!tangent &&
        (!limited || apo_line_contains_point(l, sol2, 1)))
    {
        out[*n] = sol2;
        *n += 1;
    }

    /* tangent case with two numerically close points */
    if (*n == 2 && apo_point_eq_fuzzy(out[0], out[1]))
    {
        *n = 1;
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  4. apo_is_intersecting_lines                                             */
/* ------------------------------------------------------------------------- */

int apo_is_intersecting_lines(apo_line l1, apo_line l2, int limited)
{
    apo_point ips[2];
    int n;

    n = 0;
    apo_intersect_lines(l1, l2, limited, ips, &n);
    return n > 0;
}

/* ------------------------------------------------------------------------- */
/*  5. apo_invert_shape                                                      */
/* ------------------------------------------------------------------------- */

int apo_invert_shape(apo_shape shp, apo_shape inv_circle, apo_shape *out)
{
    apo_point center;
    double r, d;
    apo_point p, closest;
    apo_line ln;
    apo_point ips_a[4];
    int ips_n;
    apo_shape p_inv;
    apo_circle cr;
    apo_line l_out;

    /* ---- point inversion ---- */
    if (apo_shape_is_point(&shp))
    {
        r = inv_circle.circle.radius;
        center = inv_circle.circle.center;
        d = apo_point_dist(shp.point, center);

        if (fabs(d) < APO_TOLERANCE)
        {
            *out = shp;
            return 1;
        }

        p = apo_point_make(center.x + (shp.point.x - center.x) * (r * r) / (d * d),
                           center.y + (shp.point.y - center.y) * (r * r) / (d * d));
        *out = apo_shape_make_point(p);
        return 1;
    }

    /* ---- line inversion ---- */
    if (apo_shape_is_line(&shp))
    {
        center = inv_circle.circle.center;

        /* line through inversion center -> itself */
        if (apo_line_contains_point(shp.line, center, 0))
        {
            *out = shp;
            return 1;
        }
        else
        {
            /* line not through center -> circle through center */
            closest = apo_line_closest_point(shp.line, center, 0);
            ln = apo_line_make(center, closest);

            ips_n = 0;
            apo_intersect_lines(shp.line, ln, 0, ips_a, &ips_n);
            if (ips_n == 1)
            {
                p = ips_a[0];
                if (apo_invert_shape(apo_shape_make_point(p), inv_circle, &p_inv))
                {
                    cr = apo_circle_make_from_2_points(center, p_inv.point);
                    *out = apo_shape_make_circle(cr);
                    return 1;
                }
            }
        }
        return 0;
    }

    /* ---- circle inversion ---- */
    if (apo_shape_is_circle(&shp))
    {
        /* concentric circles */
        if (apo_point_eq_fuzzy(shp.circle.center, inv_circle.circle.center))
        {
            apo_point pt_on_circle;
            double radius;

            pt_on_circle = apo_point_make(shp.circle.center.x + shp.circle.radius,
                                          shp.circle.center.y);
            apo_invert_shape(apo_shape_make_point(pt_on_circle), inv_circle, &p_inv);

            radius = shp.circle.center.x - p_inv.point.x;
            if (radius < 0.0)
            {
                radius = fabs(radius);
            }
            *out = apo_shape_make_circle(apo_circle_make_cr(shp.circle.center, radius));
            return 1;
        }

        /* circle passes through inversion center -> line */
        if (apo_point_lies_on_circle(inv_circle.circle.center, shp.circle))
        {
            apo_point p_on_circle;

            ln = apo_line_make(inv_circle.circle.center, shp.circle.center);
            ips_n = 0;
            apo_intersect_line_circle(ln, shp.circle, 0, ips_a, &ips_n);

            if (ips_n < 1) return 0;

            p_on_circle = ips_a[0];
            if (apo_point_eq_fuzzy(p_on_circle, inv_circle.circle.center))
            {
                if (ips_n < 2) return 0;
                p_on_circle = ips_a[1];
            }

            if (!apo_invert_shape(apo_shape_make_point(p_on_circle), inv_circle, &p_inv))
            {
                return 0;
            }

            l_out = apo_line_make_polar(p_inv.point,
                                        apo_line_angle(ln) + M_PI / 2.0, 1.0);
            *out = apo_shape_make_line(l_out);
            return 1;
        }

        /* circle does not pass through inversion center -> another circle */
        {
            apo_point p1, p2, p1_inv_pt, p2_inv_pt;
            apo_shape p1_inv_shp, p2_inv_shp;

            ln = apo_line_make(inv_circle.circle.center, shp.circle.center);
            ips_n = 0;
            apo_intersect_line_circle(ln, shp.circle, 0, ips_a, &ips_n);
            if (ips_n < 2) return 0;

            p1 = ips_a[0];
            p2 = ips_a[1];

            if (!apo_invert_shape(apo_shape_make_point(p1), inv_circle, &p1_inv_shp))
                return 0;
            if (!apo_invert_shape(apo_shape_make_point(p2), inv_circle, &p2_inv_shp))
                return 0;

            p1_inv_pt = p1_inv_shp.point;
            p2_inv_pt = p2_inv_shp.point;

            cr = apo_circle_make_from_2_points(p1_inv_pt, p2_inv_pt);
            *out = apo_shape_make_circle(cr);
            return 1;
        }
    }

    return 0;
}

/* ------------------------------------------------------------------------- */
/*  6. apo_tangents_circle_point                                             */
/* ------------------------------------------------------------------------- */

int apo_tangents_circle_point(apo_circle c, apo_point p,
                              apo_line *out, int *n)
{
    apo_circle c2;
    apo_point touch_pts[4];
    int touch_n;

    *n = 0;

    /* zero-radius circle: lines through center to point */
    if (fabs(c.radius) < APO_TOLERANCE)
    {
        out[*n] = apo_line_make(p, c.center);
        *n += 1;
        out[*n] = apo_line_make(p, c.center);
        *n += 1;
        return *n;
    }

    /* point is on circle: one tangent perpendicular to radius */
    if (apo_point_lies_on_circle(p, c))
    {
        double angle;
        apo_line s;
        s = apo_line_make(p, c.center);
        angle = apo_line_angle(s) + M_PI / 2.0;
        out[*n] = apo_line_make_polar(p, angle, 1.0);
        *n += 1;
        return *n;
    }

    /* point is inside circle: no tangents */
    if (apo_circle_contains_point(c, p))
    {
        return 0;
    }

    /* point outside circle: two tangents */
    c2 = apo_circle_make_from_2_points(p, c.center);

    touch_n = 0;
    apo_intersect_circles(c2, c, 1, touch_pts, &touch_n);

    if (touch_n >= 1)
    {
        out[*n] = apo_line_make(p, touch_pts[0]);
        *n += 1;
    }
    if (touch_n >= 2)
    {
        out[*n] = apo_line_make(p, touch_pts[1]);
        *n += 1;
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  7. apo_tangents_all                                                      */
/* ------------------------------------------------------------------------- */

int apo_tangents_all(apo_shape s1, apo_shape s2, apo_line *out, int *n)
{
    /* variables used across the function */
    apo_circle c1, c2;
    double dC1C2, rDiff, rSum, a1, a2, at, length;
    apo_line tangent;
    apo_point offset1, offset2;
    apo_line l1, l2;
    apo_point ip, c2Center;
    double c2Radius, c1Radius;
    apo_shape item1, item2;
    apo_circle circ;
    apo_line ln_data;

    *n = 0;

    /* ================================================================== */
    /*  CASE: two circles                                                  */
    /* ================================================================== */
    if (apo_shape_is_circle(&s1) && apo_shape_is_circle(&s2))
    {
        double orig_r1, orig_r2;

        /* validate first circle */
        orig_r1 = s1.circle.radius;
        if (orig_r1 != orig_r1) /* NaN check */
        {
            return 0;
        }

        if (fabs(orig_r1) < APO_TOLERANCE)
        {
            c1 = s1.circle;
            c1.radius = 0.0;
        }
        else
        {
            c1 = s1.circle;
            c1.radius = fabs(orig_r1);
        }

        /* validate second circle */
        orig_r2 = s2.circle.radius;
        if (orig_r2 != orig_r2)
        {
            return 0;
        }

        if (fabs(orig_r2) < APO_TOLERANCE)
        {
            c2 = s2.circle;
            c2.radius = 0.0;
        }
        else
        {
            c2 = s2.circle;
            c2.radius = fabs(orig_r2);
        }

        /* ensure c1 is the smaller circle */
        if (c1.radius > c2.radius)
        {
            apo_circle tc;
            tc = c1; c1 = c2; c2 = tc;
        }

        dC1C2 = apo_point_dist(c1.center, c2.center);

        /* reject (almost) concentric circles */
        if (dC1C2 < 1.0e-6)
        {
            return 0;
        }

        /* (almost) internally touching circles */
        if (apo_fuzzy_eq(dC1C2 + c1.radius, c2.radius))
        {
            tangent = apo_line_make(c2.center, c1.center);
            if (c1.radius > 0.0)
            {
                apo_line_set_len(&tangent, (dC1C2 + c1.radius) * 2.0, 1);
            }
            else
            {
                apo_line_set_len(&tangent, c2.radius * 2.0, 1);
            }
            apo_line_rotate(&tangent, M_PI / 2.0, apo_line_mid(tangent));

            out[*n] = tangent;
            *n = 1;
            return *n;
        }

        /* nested circles - no common tangents */
        if (dC1C2 + c1.radius < c2.radius)
        {
            return 0;
        }

        /* external tangents */
        rDiff = c2.radius - c1.radius;
        if (dC1C2 > rDiff)
        {
            a1 = apo_point_angle_to(c1.center, c2.center);
            a2 = asin(rDiff / dC1C2);

            /* first external tangent */
            at = a1 + a2 + M_PI / 2.0;
            offset1 = apo_point_make_polar(c1.radius, at);
            offset2 = apo_point_make_polar(c2.radius, at);
            out[*n] = apo_line_make(apo_point_add(c1.center, offset1),
                                    apo_point_add(c2.center, offset2));
            *n += 1;

            /* second external tangent (only if c2 radius > 0) */
            if (c2.radius >= APO_TOLERANCE)
            {
                at = a1 - a2 - M_PI / 2.0;
                offset1 = apo_point_make_polar(c1.radius, at);
                offset2 = apo_point_make_polar(c2.radius, at);
                out[*n] = apo_line_make(apo_point_add(c1.center, offset1),
                                        apo_point_add(c2.center, offset2));
                *n += 1;
            }
        }

        /* (almost) externally touching circles */
        rSum = c2.radius + c1.radius;
        if (apo_fuzzy_eq(dC1C2, rSum))
        {
            tangent = apo_line_make(c2.center, c1.center);
            apo_line_set_len(&tangent, c2.radius * 2.0, 1);
            apo_line_rotate(&tangent, M_PI / 2.0, apo_line_mid(tangent));
            out[*n] = tangent;
            *n += 1;
            return *n;
        }

        /* internal tangents */
        if (dC1C2 > rSum && c1.radius > 0.0)
        {
            a1 = apo_point_angle_to(c1.center, c2.center);
            a2 = asin(rSum / dC1C2);

            /* third solution */
            at = a1 + a2 + M_PI / 2.0;
            offset1 = apo_point_make_polar(c1.radius, at);
            offset2 = apo_point_make_polar(c2.radius, at);
            out[*n] = apo_line_make(apo_point_sub(c1.center, offset1),
                                    apo_point_add(c2.center, offset2));
            *n += 1;

            /* fourth solution */
            at = a1 - a2 - M_PI / 2.0;
            offset1 = apo_point_make_polar(c1.radius, at);
            offset2 = apo_point_make_polar(c2.radius, at);
            out[*n] = apo_line_make(apo_point_sub(c1.center, offset1),
                                    apo_point_add(c2.center, offset2));
            *n += 1;
        }

        return *n;
    }

    /* ================================================================== */
    /*  CASE: two lines                                                    */
    /* ================================================================== */
    if (apo_shape_is_line(&s1) && apo_shape_is_line(&s2))
    {
        l1 = s1.line;
        l2 = s2.line;

        /* reject zero-length lines */
        if (apo_line_len(l1) <= 1.0e-6 || apo_line_len(l2) <= 1.0e-6)
        {
            return 0;
        }

        /* parallel / collinear? */
        if (!apo_is_intersecting_lines(l1, l2, 0))
        {
            double dist;

            dist = apo_line_dist_to_point(l1, l2.begin, 0);
            if (dist != dist || dist > APO_TOLERANCE)
            {
                return 0; /* parallel at distance */
            }

            /* collinear: find extremes */
            {
                apo_point pts[4];
                int i, i_min, i_max;

                pts[0] = l1.begin;
                pts[1] = l1.end;
                pts[2] = l2.begin;
                pts[3] = l2.end;

                i_min = 0;
                i_max = 0;
                for (i = 1; i < 4; i++)
                {
                    if (pts[i].y > pts[i_max].y ||
                        (pts[i].y == pts[i_max].y && pts[i].x < pts[i_max].x))
                    {
                        i_max = i;
                    }
                    if (pts[i].y < pts[i_min].y ||
                        (pts[i].y == pts[i_min].y && pts[i].x > pts[i_min].x))
                    {
                        i_min = i;
                    }
                }

                out[*n] = apo_line_make(pts[i_min], pts[i_max]);
                *n += 1;
            }
        }
        else
        {
            /* intersecting lines: angle bisectors */
            apo_point ll_ips[2];
            int ll_n;

            ll_n = 0;
            apo_intersect_lines(l1, l2, 0, ll_ips, &ll_n);
            if (ll_n > 0)
            {
                ip = ll_ips[0];
                a1 = (apo_line_angle(l1) + apo_line_angle(l2)) / 2.0;
                a2 = a1 + M_PI / 2.0;
                length = (apo_line_len(l1) + apo_line_len(l2)) / 2.0;

                out[*n] = apo_line_make_polar(ip, a1, length);
                *n += 1;
                out[*n] = apo_line_make_polar(ip, a2, length);
                *n += 1;
            }
        }

        return *n;
    }

    /* ================================================================== */
    /*  CASE: circle + line (either order)                                  */
    /* ================================================================== */
    if ((apo_shape_is_circle(&s1) && apo_shape_is_line(&s2)) ||
        (apo_shape_is_line(&s1) && apo_shape_is_circle(&s2)))
    {
        /* extract circle and line */
        if (apo_shape_is_circle(&s1))
        {
            circ = s1.circle;
            ln_data = s2.line;
        }
        else
        {
            circ = s2.circle;
            ln_data = s1.line;
        }

        /* reject zero-length line */
        if (apo_line_len(ln_data) <= 1.0e-6)
        {
            return 0;
        }

        circ.radius = fabs(circ.radius);
        c2Radius = circ.radius;
        c2Center = circ.center;
        a1 = apo_line_angle(ln_data);
        c1Radius = (c2Radius > apo_line_len(ln_data) / 2.0)
                       ? c2Radius
                       : (apo_line_len(ln_data) / 2.0);

        /* perpendicular diameter */
        ip = apo_line_closest_point(ln_data, c2Center, 0);
        if (apo_point_eq_fuzzy(ip, c2Center))
        {
            apo_point line_circle_ips[4];
            int lc_n;

            lc_n = 0;
            apo_intersect_line_circle(ln_data, circ, 0, line_circle_ips, &lc_n);
            if (lc_n < 1) return 0;

            ln_data = apo_line_make(c2Center, line_circle_ips[0]);
            apo_line_rotate(&ln_data, M_PI / 2.0, c2Center);
        }
        else
        {
            ln_data = apo_line_make(c2Center, ip);
        }

        apo_line_set_len(&ln_data, c2Radius, 1);
        apo_line_reverse(&ln_data);
        apo_line_set_len(&ln_data, c2Radius * 2.0, 1);

        /* first parallel tangent (angle a1) */
        out[*n] = apo_line_make_polar(ln_data.begin, a1, c1Radius);
        *n += 1;

        /* second parallel tangent (opposite direction) */
        if (c2Radius > 0.0)
        {
            a2 = a1 + M_PI;
            out[*n] = apo_line_make_polar(ln_data.end, a2, c1Radius);
            *n += 1;
        }

        return *n;
    }

    /* ================================================================== */
    /*  CASE: point shapes                                                  */
    /* ================================================================== */
    if (apo_shape_is_point(&s1) || apo_shape_is_point(&s2))
    {
        if (apo_shape_is_point(&s1))
        {
            item1 = apo_shape_make_circle(apo_circle_make_cr(s1.point, 0.0));
        }
        else
        {
            item1 = s1;
        }

        if (apo_shape_is_point(&s2))
        {
            item2 = apo_shape_make_circle(apo_circle_make_cr(s2.point, 0.0));
        }
        else
        {
            item2 = s2;
        }

        return apo_tangents_all(item1, item2, out, n);
    }

    /* unsupported */
    return 0;
}

/* ------------------------------------------------------------------------- */
/*  8. apo_angle_bisectors                                                   */
/* ------------------------------------------------------------------------- */

int apo_angle_bisectors(apo_line l1, apo_line l2, apo_line *out, int *n)
{
    double angle1, angle2;
    apo_point ips[2];
    int ips_n;

    *n = 0;

    angle1 = (apo_line_angle(l1) + apo_line_angle(l2)) / 2.0;
    angle2 = angle1 + M_PI / 2.0;

    ips_n = 0;
    apo_intersect_lines(l1, l2, 0, ips, &ips_n);
    if (ips_n == 0)
    {
        return 0;
    }

    out[0] = apo_line_make_polar(ips[0], angle1, 1.0);
    out[1] = apo_line_make_polar(ips[0], angle2, 1.0);
    *n = 2;

    return 2;
}

/* ------------------------------------------------------------------------- */
/*  9. apo_homothetic_centers                                                */
/* ------------------------------------------------------------------------- */

void apo_homothetic_centers(apo_circle c1, apo_circle c2,
                            apo_point *ext, apo_point *intr)
{
    apo_point center1, center2;
    double radius1, radius2;
    int sameC, sameR, zeroR1, zeroR2;
    apo_point pos, v1, v2;
    apo_line axis, ol;
    double a;
    apo_point ips_a[2];
    int ips_n;

    /* initialize to undefined */
    *ext = apo_point_undefined();
    *intr = apo_point_undefined();

    center1 = c1.center;
    center2 = c2.center;
    radius1 = fabs(c1.radius);
    radius2 = fabs(c2.radius);

    /* reject invalid data */
    if (!center1.valid || !center2.valid ||
        radius1 != radius1 || radius2 != radius2)
    {
        *ext = apo_point_invalid();
        *intr = apo_point_invalid();
        return;
    }

    sameC = apo_point_eq_fuzzy(center1, center2);
    sameR = apo_fuzzy_eq(radius1, radius2);
    zeroR1 = radius1 < APO_TOLERANCE;
    zeroR2 = radius2 < APO_TOLERANCE;

    if (zeroR1) radius1 = 0.0;
    if (zeroR2) radius2 = 0.0;

    if (sameR)
    {
        *ext = apo_point_invalid();  /* external: infinite or none */
        if (zeroR1 && zeroR2)
        {
            *intr = apo_point_invalid();  /* internal: none */
        }
        else
        {
            *intr = apo_point_mid(center1, center2);
        }
    }
    else
    {
        if (zeroR1)
        {
            *ext = center1;
            *intr = center1;
        }
        else if (zeroR2)
        {
            *ext = center2;
            *intr = center2;
        }
        else if (sameC)
        {
            pos = apo_point_mid(center1, center2);
            *ext = pos;
            *intr = pos;
        }
    }

    /* compute remaining undefined centers */
    if (apo_point_is_undefined(*ext) || apo_point_is_undefined(*intr))
    {
        axis = apo_line_make(center1, center2);
        a = apo_line_angle(axis) + M_PI / 2.0;
        v1 = apo_point_make_polar(radius1, a);
    }

    /* external homothetic center */
    if (apo_point_is_undefined(*ext))
    {
        v2 = apo_point_make_polar(radius2, a);
        ol = apo_line_make(apo_point_add(v1, center1),
                           apo_point_add(v2, center2));
        ips_n = 0;
        apo_intersect_lines(axis, ol, 0, ips_a, &ips_n);
        if (ips_n == 1 && ips_a[0].valid)
        {
            *ext = ips_a[0];
        }
        else
        {
            *ext = apo_point_invalid();
        }
    }

    /* internal homothetic center */
    if (apo_point_is_undefined(*intr))
    {
        v2 = apo_point_make_polar(radius2, a + M_PI);
        ol = apo_line_make(apo_point_add(v1, center1),
                           apo_point_add(v2, center2));
        ips_n = 0;
        apo_intersect_lines(axis, ol, 0, ips_a, &ips_n);
        if (ips_n == 1 && ips_a[0].valid)
        {
            *intr = ips_a[0];
        }
        else
        {
            *intr = apo_point_invalid();
        }
    }
}

/* ------------------------------------------------------------------------- */
/*  10. apo_similarity_axes                                                  */
/* ------------------------------------------------------------------------- */

int apo_similarity_axes(apo_circle c1, apo_circle c2, apo_circle c3,
                        apo_line *out, int *n)
{
    apo_point hc12_ext, hc12_int, hc13_ext, hc13_int, hc23_ext, hc23_int;
    apo_point h_ext[3], h_int[3];
    int n_ext, n_int;
    double d12, d13, d23;
    int i;

    *n = 0;

    /* get homothetic centers for each pair */
    apo_homothetic_centers(c1, c2, &hc12_ext, &hc12_int);
    apo_homothetic_centers(c1, c3, &hc13_ext, &hc13_int);
    apo_homothetic_centers(c2, c3, &hc23_ext, &hc23_int);

    /* collect external homothetic centers (filtering invalid) */
    n_ext = 0;
    if (hc12_ext.valid) { h_ext[n_ext] = hc12_ext; n_ext++; }
    if (hc13_ext.valid) { h_ext[n_ext] = hc13_ext; n_ext++; }
    if (hc23_ext.valid) { h_ext[n_ext] = hc23_ext; n_ext++; }

    /* collect internal homothetic centers (filtering invalid) */
    n_int = 0;
    if (hc12_int.valid) { h_int[n_int] = hc12_int; n_int++; }
    if (hc13_int.valid) { h_int[n_int] = hc13_int; n_int++; }
    if (hc23_int.valid) { h_int[n_int] = hc23_int; n_int++; }

    /* --- external homothetic centers as a similarity axis --- */

    /* exactly 2 valid external centers */
    if (n_ext == 2)
    {
        out[*n] = apo_line_make(h_ext[0], h_ext[1]);
        *n += 1;
    }
    /* all 3 external centers are valid */
    else if (n_ext > 2)
    {
        d12 = apo_point_dist(h_ext[0], h_ext[1]);
        d13 = apo_point_dist(h_ext[0], h_ext[2]);
        d23 = apo_point_dist(h_ext[1], h_ext[2]);

        if (d12 != d12 || d13 != d13 || d23 != d23)
        {
            return *n; /* NaN detected */
        }

        if (d13 > d12)
        {
            if (apo_fuzzy_eq(d23, d13))
            {
                out[*n] = apo_line_make(apo_point_mid(h_ext[0], h_ext[1]),
                                        h_ext[2]);
                *n += 1;
            }
            else if (d23 > d13)
            {
                out[*n] = apo_line_make(h_ext[1], h_ext[2]);
                *n += 1;
            }
            else
            {
                out[*n] = apo_line_make(h_ext[0], h_ext[2]);
                *n += 1;
            }
        }
        else
        {
            if (apo_fuzzy_eq(d23, d12))
            {
                out[*n] = apo_line_make(apo_point_mid(h_ext[2], h_ext[0]),
                                        h_ext[1]);
                *n += 1;
            }
            else if (d23 > d12)
            {
                out[*n] = apo_line_make(h_ext[1], h_ext[2]);
                *n += 1;
            }
            else
            {
                out[*n] = apo_line_make(h_ext[0], h_ext[1]);
                *n += 1;
            }
        }
    }

    /* --- lines from each external center to partner internal centers --- */
    for (i = 0; i < n_ext; i++)
    {
        double d1, d2;

        if (n_int < 2) break;

        d1 = apo_point_dist(h_ext[i], h_int[(i + 1) % 3]);
        d2 = apo_point_dist(h_ext[i], h_int[(i + 2) % 3]);

        if (d1 != d1 || d2 != d2) continue;

        if (apo_fuzzy_eq(d1, d2))
        {
            out[*n] = apo_line_make(h_ext[i], apo_point_mid(h_int[(i + 1) % 3],
                                                            h_int[(i + 2) % 3]));
            *n += 1;
        }
        else if (d1 > d2)
        {
            out[*n] = apo_line_make(h_ext[i], h_int[(i + 1) % 3]);
            *n += 1;
        }
        else
        {
            out[*n] = apo_line_make(h_ext[i], h_int[(i + 2) % 3]);
            *n += 1;
        }
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  11. apo_power_center                                                     */
/* ------------------------------------------------------------------------- */

/* static: radical axis of two circles */
static apo_line make_radical_axis(apo_circle c1, apo_circle c2)
{
    apo_point v, offset, v_plus, v_minus;
    double d, dir, d1;

    /* invalid data check */
    if (!c1.center.valid || !c2.center.valid ||
        c1.radius != c1.radius || c2.radius != c2.radius)
    {
        return apo_line_undefined();
    }

    v = apo_point_sub(c2.center, c1.center);
    d = apo_point_mag(v);

    /* concentric circles: no radical axis */
    if (d < APO_TOLERANCE)
    {
        return apo_line_undefined();
    }

    dir = apo_point_angle(v);

    /* distance from c1 center along axis */
    d1 = (d + (c1.radius / d) * c1.radius - (c2.radius / d) * c2.radius) / 2.0;

    /* position on central axis */
    apo_point_set_mag(&v, d1);
    v = apo_point_add(v, c1.center);

    /* offset perpendicular to axis */
    offset = apo_point_make_polar(50.0, dir + M_PI / 2.0);
    v_plus = apo_point_add(v, offset);
    v_minus = apo_point_sub(v, offset);

    return apo_line_make(v_minus, v_plus);
}

apo_point apo_power_center(apo_circle c1, apo_circle c2, apo_circle c3)
{
    apo_line radical_axis1, radical_axis2;
    apo_point ips[2];
    int ips_n;

    radical_axis1 = make_radical_axis(c1, c2);
    radical_axis2 = make_radical_axis(c1, c3);

    ips_n = 0;
    apo_intersect_lines(radical_axis1, radical_axis2, 0, ips, &ips_n);

    if (ips_n == 0)
    {
        return apo_point_invalid();
    }
    return ips[0];
}

/* ------------------------------------------------------------------------- */
/*  12. apo_pole                                                             */
/* ------------------------------------------------------------------------- */

apo_point apo_pole(apo_circle c, apo_line polar)
{
    double r, op, op_inverse;
    apo_point center, p, v;

    r = c.radius;
    center = c.center;

    p = apo_line_closest_point(polar, center, 0);

    /* if center is on the polar line, pole is at infinity */
    if (!p.valid)
    {
        return apo_point_undefined();
    }

    op = apo_point_dist(center, p);
    if (fabs(op) < APO_TOLERANCE)
    {
        return apo_point_undefined();
    }

    op_inverse = (r * r) / op;

    v = apo_point_sub(p, center);
    apo_point_set_mag(&v, op_inverse);

    return apo_point_add(center, v);
}

/* ------------------------------------------------------------------------- */
/*  13. apo_common_intersection_3_circles                                    */
/* ------------------------------------------------------------------------- */

apo_point apo_common_intersection_3_circles(apo_circle c1, apo_circle c2,
                                            apo_circle c3)
{
    apo_point ips1[4], ips2[4];
    int n1, n2;
    apo_point p1_1, p1_2, p2_1, p2_2;

    n1 = 0;
    apo_intersect_circles(c1, c2, 0, ips1, &n1);

    n2 = 0;
    apo_intersect_circles(c1, c3, 0, ips2, &n2);

    if (n1 != 2 || n2 != 2)
    {
        return apo_point_invalid();
    }

    p1_1 = ips1[0];
    p1_2 = ips1[1];
    p2_1 = ips2[0];
    p2_2 = ips2[1];

    if (apo_point_eq_fuzzy(p1_1, p2_1) || apo_point_eq_fuzzy(p1_1, p2_2))
    {
        return p1_1;
    }

    if (apo_point_eq_fuzzy(p1_2, p2_1) || apo_point_eq_fuzzy(p1_2, p2_2))
    {
        return p1_2;
    }

    return apo_point_invalid();
}
