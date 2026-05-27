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

#include "apollonius.h"
#include "apollonius_internal.h"

/* ------------------------------------------------------------------------- */
/*  internal opaque type definitions                                         */
/* ------------------------------------------------------------------------- */

struct apo_object {
    apo_shape_array objects;
};

struct apo_solution {
    apo_circle_array circles;
};

/* ------------------------------------------------------------------------- */
/*  static utilities                                                         */
/* ------------------------------------------------------------------------- */

/* C89 NaN detection: NaN is the only value where x != x */
static int is_nan(double x)
{
    return x != x;
}

/* Check if apo_point is undefined (NaN, NaN, valid=0) -- unused */
#if 0
static int point_is_undefined(apo_point p)
{
    return !p.valid && is_nan(p.x) && is_nan(p.y);
}
#endif

/* Check if point is finite (not NaN, not Inf) -- unused in solvers */
#if 0
static int point_is_finite(apo_point p)
{
    double mag;
    mag = apo_point_mag(p);
    if (is_nan(mag))         return 0;
    if (mag != 0.0 && mag * 2.0 == mag) return 0;
    return 1;
}
#endif

/* ------------------------------------------------------------------------- */
/*  ppl_solve: inversion-based solver for two points and a line              */
/* ------------------------------------------------------------------------- */

static void ppl_solve(apo_point p1, apo_point p2, apo_line line,
                       apo_circle *out, int *n)
{
    apo_shape inv_circle, line_inv, p2_inv;
    apo_line tangents[4];
    int tn, i;
    apo_shape res_circle;

    *n = 0;

    inv_circle = apo_shape_make_circle(apo_circle_make_cr(p1, 10.0));

    if (!apo_invert_shape(apo_shape_make_line(line), inv_circle, &line_inv) ||
        !apo_invert_shape(apo_shape_make_point(p2), inv_circle, &p2_inv))
    {
        return;
    }

    tn = 0;
    apo_tangents_circle_point(line_inv.circle, p2_inv.point, tangents, &tn);

    for (i = 0; i < tn; i++)
    {
        if (apo_invert_shape(apo_shape_make_line(tangents[i]), inv_circle,
                             &res_circle) &&
            apo_shape_is_circle(&res_circle))
        {
            out[*n] = res_circle.circle;
            *n += 1;
        }
    }
}

/* ------------------------------------------------------------------------- */
/*  ppc_inner: solver for two points and a circle when one point is on the
    circle                                                                    */
/* ------------------------------------------------------------------------- */

static void ppc_inner(apo_point p_on_circle, apo_point p_other,
                       apo_circle c, apo_circle *out, int *n)
{
    apo_line l1, l2;
    apo_point m;
    apo_point ips[2];
    int ips_n;

    *n = 0;

    l1 = apo_line_make(c.center, p_on_circle);
    m  = apo_point_mid(p_on_circle, p_other);
    l2 = apo_line_make_polar(m,
          apo_point_angle_to(p_other, p_on_circle) + M_PI / 2.0, 1.0);

    ips_n = 0;
    apo_intersect_lines(l1, l2, 0, ips, &ips_n);

    if (ips_n == 1)
    {
        out[0] = apo_circle_make_cr(ips[0],
                                     apo_point_dist(ips[0], p_on_circle));
        *n = 1;
    }
}

/* ------------------------------------------------------------------------- */
/*  classify_ips_by_side: helper for CCC solver -- splits intersection
    points into right and left sides of a line                               */
/* ------------------------------------------------------------------------- */

static void classify_ips_by_side(apo_point *ips, int ips_n, apo_line axis,
                                  apo_point *right_ips, int *right_n,
                                  apo_point *left_ips, int *left_n)
{
    int i;

    *right_n = 0;
    *left_n  = 0;

    for (i = 0; i < ips_n; i++)
    {
        if (apo_line_side_of_point(axis, ips[i]) == APO_SIDE_RIGHT)
        {
            right_ips[*right_n] = ips[i];
            *right_n += 1;
        }
        else
        {
            left_ips[*left_n] = ips[i];
            *left_n += 1;
        }
    }
}

/* ------------------------------------------------------------------------- */
/*  stub helpers (originally empty C++ stubs)                                */
/* ------------------------------------------------------------------------- */

static void get_circles_2tr(apo_line l1, apo_line l2, double radius,
                             apo_circle *out, int *n)
{
    (void)l1;
    (void)l2;
    (void)radius;
    (void)out;
    *n = 0;
}

static void get_solutions_ccc_alt(apo_circle c1, apo_circle c2, apo_circle c3,
                                   apo_circle *out, int *n)
{
    (void)c1;
    (void)c2;
    (void)c3;
    (void)out;
    *n = 0;
}

static void verify_circles(apo_circle *cand, int *n,
                            apo_circle rc1, apo_circle rc2, apo_circle rc3)
{
    (void)cand;
    (void)n;
    (void)rc1;
    (void)rc2;
    (void)rc3;
    /* This is a stub in the original; verify is a template with no
       specialization, so it is a no-op */
}

/* ========================================================================= */
/*  Solver implementations                                                   */
/* ========================================================================= */

/* ------------------------------------------------------------------------- */
/*  1. apo_solve_ppp -- three points                                         */
/* ------------------------------------------------------------------------- */

int apo_solve_ppp(apo_point p1, apo_point p2, apo_point p3,
                   apo_circle *out, int *n)
{
    apo_circle c;

    *n = 0;
    c  = apo_circle_make_from_3_points(p1, p2, p3);

    if (c.center.valid)
    {
        out[0] = c;
        *n = 1;
    }
    return *n;
}

/* ------------------------------------------------------------------------- */
/*  2. apo_solve_ppl -- two points, one line                                 */
/* ------------------------------------------------------------------------- */

int apo_solve_ppl(apo_point p1, apo_point p2, apo_line l,
                   apo_circle *out, int *n)
{
    int swap;

    *n = 0;
    swap = 0;

    if (apo_line_contains_point(l, p1, 1))
    {
        swap = 1;
        if (apo_line_contains_point(l, p2, 1))
        {
            return 0;
        }
    }

    if (swap)
    {
        ppl_solve(p2, p1, l, out, n);
    }
    else
    {
        ppl_solve(p1, p2, l, out, n);
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  3. apo_solve_ppc -- two points, one circle                               */
/* ------------------------------------------------------------------------- */

int apo_solve_ppc(apo_point p1, apo_point p2, apo_circle c,
                   apo_circle *out, int *n)
{
    apo_shape inv_circle, circle_inv, p2_inv;
    apo_line tangents[4];
    int tn, i;
    apo_shape res_circle;

    *n = 0;

    /* Both points on circle -> return the circle itself */
    if (apo_point_lies_on_circle(p1, c) && apo_point_lies_on_circle(p2, c))
    {
        out[0] = c;
        *n = 1;
        return *n;
    }

    /* One point is on the circle */
    if (apo_point_lies_on_circle(p1, c))
    {
        ppc_inner(p1, p2, c, out, n);
        return *n;
    }
    if (apo_point_lies_on_circle(p2, c))
    {
        ppc_inner(p2, p1, c, out, n);
        return *n;
    }

    /* General case: inversion centered at p1 */
    inv_circle = apo_shape_make_circle(apo_circle_make_cr(p1, 10.0));

    if (!apo_invert_shape(apo_shape_make_circle(c), inv_circle, &circle_inv) ||
        !apo_invert_shape(apo_shape_make_point(p2), inv_circle, &p2_inv))
    {
        return 0;
    }

    tn = 0;
    apo_tangents_circle_point(circle_inv.circle, p2_inv.point,
                               tangents, &tn);

    for (i = 0; i < tn; i++)
    {
        if (apo_invert_shape(apo_shape_make_line(tangents[i]), inv_circle,
                             &res_circle) &&
            apo_shape_is_circle(&res_circle))
        {
            out[*n] = res_circle.circle;
            *n += 1;
        }
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  4. apo_solve_pll -- one point, two lines                                 */
/* ------------------------------------------------------------------------- */

int apo_solve_pll(apo_point p, apo_line l1, apo_line l2,
                   apo_circle *out, int *n)
{
    apo_point ll_ips[2];
    int ll_n;
    apo_line bisectors[4];
    int nb, k;
    int on_line1, on_line2, on_bisector;
    apo_point centers[64];
    int nc;

    *n = 0;

    ll_n = 0;
    apo_intersect_lines(l1, l2, 0, ll_ips, &ll_n);

    nb = 0;
    apo_angle_bisectors(l1, l2, bisectors, &nb);

    on_line1 = apo_line_contains_point(l1, p, 0);
    on_line2 = apo_line_contains_point(l2, p, 0);

    on_bisector = 0;
    for (k = 0; k < nb; k++)
    {
        if (apo_line_contains_point(bisectors[k], p, 0))
        {
            on_bisector = 1;
            break;
        }
    }

    nc = 0;

    /* ---- case: lines are parallel ---- */
    if (ll_n == 0)
    {
        apo_point s, closest, ctr;
        apo_line middle_line;
        apo_circle circle;
        apo_point ips2[4];
        int ips2_n;

        s = l1.begin;
        closest = apo_line_closest_point(l2, s, 0);
        ctr = apo_point_mid(s, closest);
        middle_line = l1;
        apo_line_move_to(&middle_line,
                          apo_point_add(ctr,
                            apo_point_sub(middle_line.begin, middle_line.begin)));
        /* Actually: move by (center - middle_line.begin) */
        {
            apo_point offset;
            offset = apo_point_sub(ctr, middle_line.begin);
            apo_line_move_by(&middle_line, offset);
        }

        circle = apo_circle_make_cr(p, apo_point_dist(ctr, s));

        ips2_n = 0;
        apo_intersect_line_circle(middle_line, circle, 0, ips2, &ips2_n);

        if (ips2_n > 0)
        {
            int ci;
            for (ci = 0; ci < ips2_n; ci++)
            {
                centers[nc] = ips2[ci];
                nc++;
            }
        }
    }

    /* ---- case: point on line1 or line2 ---- */
    else if (on_line1 || on_line2)
    {
        apo_line l_choice;
        apo_line ortho;
        double line_angle;

        l_choice = on_line1 ? l1 : l2;
        line_angle = apo_line_angle(l_choice);
        ortho = apo_line_make_polar(p, line_angle + M_PI / 2.0, 1.0);

        for (k = 0; k < nb; k++)
        {
            apo_point bis_ips[2];
            int bis_n;

            bis_n = 0;
            apo_intersect_lines(bisectors[k], ortho, 0, bis_ips, &bis_n);

            if (bis_n == 1)
            {
                centers[nc] = bis_ips[0];
                nc++;
            }
        }
    }

    /* ---- general case ---- */
    else
    {
        apo_point center_cand[64];
        int ncand;

        ncand = 0;

        /* ---- point on bisector ---- */
        if (on_bisector)
        {
            if (ll_n != 1)
            {
                return 0;
            }

            {
                double rp, dp, dc1, dc2, f1, f2, r1, r2;
                int bk;

                rp = apo_line_dist_to_point(l1, p, 0);
                dp = apo_point_dist(ll_ips[0], p);

                dc1 = dp + rp;
                dc2 = dp - rp;
                f1  = dp / dc1;
                f2  = dp / dc2;
                r1  = rp * f1;
                r2  = rp * f2;

                for (bk = 0; bk < nb; bk++)
                {
                    double a;
                    apo_line bisector;
                    apo_point polar1, polar2, polar3, polar4;

                    bisector = bisectors[bk];
                    a = apo_line_angle(bisector);

                    polar1 = apo_point_make_polar(dp + r2, a);
                    center_cand[ncand] = apo_point_add(ll_ips[0], polar1);
                    ncand++;

                    polar2 = apo_point_make_polar(dp - r1, a);
                    center_cand[ncand] = apo_point_add(ll_ips[0], polar2);
                    ncand++;

                    polar3 = apo_point_make_polar(dp + r2, a + M_PI);
                    center_cand[ncand] = apo_point_add(ll_ips[0], polar3);
                    ncand++;

                    polar4 = apo_point_make_polar(dp - r1, a + M_PI);
                    center_cand[ncand] = apo_point_add(ll_ips[0], polar4);
                    ncand++;
                }
            }
        }

        /* ---- point NOT on bisector (general) ---- */
        else
        {
            apo_circle circles[16];
            int cn, ci;

            cn = 0;
            get_circles_2tr(l1, l2, 10.0, circles, &cn);

            if (cn == 0)
            {
                return 0;
            }

            for (ci = 0; ci < cn; ci++)
            {
                apo_circle circle;
                apo_point e, g, h;
                apo_line line, l1_line, l2_line;
                apo_point lc_ips[4];
                int lc_n;
                int bk;

                circle = circles[ci];
                e = circle.center;

                /* line from intersection to point (or parallel line through
                   point) */
                if (ll_n == 0)
                {
                    line = l1;
                    apo_line_move_to(&line, p);
                }
                else
                {
                    line = apo_line_make(ll_ips[0], p);
                }

                lc_n = 0;
                apo_intersect_line_circle(line, circle, 0, lc_ips, &lc_n);
                if (lc_n != 2)
                {
                    continue;
                }

                g = lc_ips[0];
                h = lc_ips[1];

                l1_line = apo_line_make(e, g);
                apo_line_move_to(&l1_line, p);

                l2_line = apo_line_make(e, h);
                apo_line_move_to(&l2_line, p);

                for (bk = 0; bk < nb; bk++)
                {
                    apo_point t1[2], t2[2];
                    int t1_n, t2_n;

                    t1_n = 0;
                    apo_intersect_lines(l1_line, bisectors[bk], 0,
                                        t1, &t1_n);
                    if (t1_n > 0)
                    {
                        int ci2;
                        for (ci2 = 0; ci2 < t1_n; ci2++)
                        {
                            center_cand[ncand] = t1[ci2];
                            ncand++;
                        }
                    }

                    t2_n = 0;
                    apo_intersect_lines(l2_line, bisectors[bk], 0,
                                        t2, &t2_n);
                    if (t2_n > 0)
                    {
                        int ci2;
                        for (ci2 = 0; ci2 < t2_n; ci2++)
                        {
                            center_cand[ncand] = t2[ci2];
                            ncand++;
                        }
                    }
                }
            }
        }

        /* --- validate center candidates --- */
        {
            int ci;
            for (ci = 0; ci < ncand; ci++)
            {
                apo_point cc;
                double d_line1, d_line2, d_point;

                cc = center_cand[ci];
                d_line1 = apo_line_dist_to_point(l1, cc, 0);
                d_line2 = apo_line_dist_to_point(l2, cc, 0);
                d_point = apo_point_dist(cc, p);

                if (apo_fuzzy_eq(d_line1, d_point) &&
                    apo_fuzzy_eq(d_line2, d_point))
                {
                    centers[nc] = cc;
                    nc++;
                }
            }
        }

        /* --- deduplicate centers --- */
        {
            apo_point unique_centers[64];
            int nu;
            int ci;

            nu = apo_point_get_unique(centers, nc, unique_centers);
            nc = 0;
            for (ci = 0; ci < nu; ci++)
            {
                centers[nc] = unique_centers[ci];
                nc++;
            }
        }
    }

    /* ---- produce output circles from centers ---- */
    {
        int ci;
        for (ci = 0; ci < nc; ci++)
        {
            double r;
            r = apo_point_dist(centers[ci], p);
            if (apo_fuzzy_eq(r, 0.0))
            {
                continue;
            }
            out[*n] = apo_circle_make_cr(centers[ci], r);
            *n += 1;
        }
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  5. apo_solve_plc -- one point, one line, one circle                      */
/* ------------------------------------------------------------------------- */

int apo_solve_plc(apo_point p, apo_line l, apo_circle c,
                   apo_circle *out, int *n)
{
    apo_point a, f, cf, ce;
    apo_line ortho;
    apo_point d1, e1;
    int i;
    apo_point center_candidates[64];
    int nc;
    apo_point ds[2], es[2];

    *n = 0;
    a = p;
    f = apo_line_closest_point(l, c.center, 0);
    ortho = apo_line_make(c.center, f);
    cf   = apo_point_sub(f, c.center);
    ce   = cf;
    apo_point_set_mag(&ce, c.radius);

    d1 = apo_point_add(c.center, ce);
    e1 = apo_point_sub(c.center, ce);

    ds[0] = d1;  ds[1] = e1;
    es[0] = e1;  es[1] = d1;

    nc = 0;

    for (i = 0; i < 2; i++)
    {
        apo_point d, e;
        apo_point ips_buf[4];
        int ips_n;

        d = ds[i];
        e = es[i];

        /* ---- special case: a is on the orthogonal line cf ---- */
        if (apo_line_dist_to_point(ortho, a, 0) < APO_TOLERANCE)
        {
            apo_line da_;
            apo_line par;
            apo_point a_, f_;
            apo_line a_e, f_p;
            apo_point p_point;
            apo_point apm;
            double m_val;
            apo_circle circ;
            apo_line par2;

            da_ = apo_line_make(d, f);
            apo_line_rotate(&da_, M_PI / 4.0, d);

            par = l;
            apo_line_move_to(&par, a);

            ips_n = 0;
            apo_intersect_lines(da_, par, 0, ips_buf, &ips_n);
            if (ips_n != 1) continue;
            a_ = ips_buf[0];

            ips_n = 0;
            apo_intersect_lines(da_, l, 0, ips_buf, &ips_n);
            if (ips_n != 1) continue;
            f_ = ips_buf[0];

            a_e = apo_line_make(a_, e);
            f_p = a_e;
            apo_line_move_to(&f_p, f_);

            ips_n = 0;
            apo_intersect_lines(f_p, ortho, 0, ips_buf, &ips_n);
            if (ips_n != 1) continue;
            p_point = ips_buf[0];

            apm = apo_point_mid(a, p_point);
            m_val = apo_line_dist_to_point(l, apm, 0);
            circ = apo_circle_make_cr(a, m_val);
            par2 = l;
            apo_line_move_to(&par2, apm);

            ips_n = 0;
            apo_intersect_line_circle(par2, circ, 0, ips_buf, &ips_n);
            {
                int ci;
                for (ci = 0; ci < ips_n; ci++)
                {
                    center_candidates[nc] = ips_buf[ci];
                    nc++;
                }
            }
        }

        /* ---- special case: point is on the line ---- */
        else if (apo_line_contains_point(l, a, 0))
        {
            apo_line ea;
            apo_point i1;
            apo_line ci1_line;
            apo_line ortho_a;

            ea = apo_line_make(e, a);
            ips_n = 0;
            apo_intersect_line_circle(ea, c, 0, ips_buf, &ips_n);
            if (ips_n < 2) continue;

            i1 = ips_buf[0];
            if (apo_point_eq_fuzzy(i1, e))
            {
                i1 = ips_buf[1];
            }

            ci1_line = apo_line_make(c.center, i1);
            ortho_a = apo_line_make_polar(a, apo_line_angle(l) + M_PI / 2.0,
                                           1.0);

            ips_n = 0;
            apo_intersect_lines(ortho_a, ci1_line, 0, ips_buf, &ips_n);
            if (ips_n != 1) continue;

            center_candidates[nc] = ips_buf[0];
            nc++;
        }

        /* ---- general case ---- */
        else
        {
            apo_line da;
            apo_point m_pt;
            apo_circle efa;
            apo_point p_pt;
            apo_line ap_line, ap_ortho;
            apo_line tangents[4];
            int tn, k;

            da = apo_line_make(d, a);

            ips_n = 0;
            apo_intersect_lines(da, l, 0, ips_buf, &ips_n);
            if (ips_n != 1) continue;
            m_pt = ips_buf[0];

            efa = apo_circle_make_from_3_points(e, f, a);

            ips_n = 0;
            apo_intersect_line_circle(da, efa, 0, ips_buf, &ips_n);
            if (ips_n < 1) continue;
            p_pt = ips_buf[0];
            if (apo_point_eq_fuzzy(p_pt, a) && ips_n > 1)
            {
                p_pt = ips_buf[1];
            }

            ap_line = apo_line_make(a, p_pt);
            ap_ortho = ap_line;
            apo_line_rotate(&ap_ortho, M_PI / 2.0,
                             apo_line_mid(ap_line));

            tn = 0;
            apo_tangents_circle_point(efa, m_pt, tangents, &tn);

            for (k = 0; k < tn; k++)
            {
                apo_line tangent;
                double mt;
                apo_point mu;
                apo_point u, v;
                apo_line orth_u, orth_v;
                apo_point pps[4];
                int pps_n;

                tangent = tangents[k];
                mt = apo_line_len(tangent);

                mu = apo_point_sub(l.end, l.begin);
                apo_point_set_mag(&mu, mt);

                u = apo_point_add(m_pt, mu);
                v = apo_point_sub(m_pt, mu);

                orth_u = l;
                apo_line_rotate(&orth_u, M_PI / 2.0, u);

                orth_v = l;
                apo_line_rotate(&orth_v, M_PI / 2.0, v);

                pps_n = 0;
                apo_intersect_lines(orth_u, ap_ortho, 0, pps, &pps_n);
                {
                    int ci;
                    for (ci = 0; ci < pps_n; ci++)
                    {
                        center_candidates[nc] = pps[ci];
                        nc++;
                    }
                }

                pps_n = 0;
                apo_intersect_lines(orth_v, ap_ortho, 0, pps, &pps_n);
                {
                    int ci;
                    for (ci = 0; ci < pps_n; ci++)
                    {
                        center_candidates[nc] = pps[ci];
                        nc++;
                    }
                }
            }
        }
    }

    /* ---- create circles from center candidates ---- */
    {
        int ci;
        for (ci = 0; ci < nc; ci++)
        {
            out[*n] = apo_circle_make_cr(center_candidates[ci],
                         apo_point_dist(center_candidates[ci], a));
            *n += 1;
        }
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  6. apo_solve_pcc -- one point, two circles                               */
/* ------------------------------------------------------------------------- */

int apo_solve_pcc(apo_point p, apo_circle c1, apo_circle c2,
                   apo_circle *out, int *n)
{
    double r_inv;
    apo_shape inv_circle;
    apo_shape c1_inv, c2_inv;
    apo_line tangents[8];
    int tn, i;

    *n = 0;

    r_inv = c1.radius;
    if (c2.radius > c1.radius)
    {
        r_inv = c2.radius;
    }

    inv_circle = apo_shape_make_circle(apo_circle_make_cr(p, r_inv));

    if (!apo_invert_shape(apo_shape_make_circle(c1), inv_circle, &c1_inv) ||
        !apo_invert_shape(apo_shape_make_circle(c2), inv_circle, &c2_inv))
    {
        return 0;
    }

    tn = 0;
    apo_tangents_all(c1_inv, c2_inv, tangents, &tn);

    for (i = 0; i < tn; i++)
    {
        apo_shape res_shape;

        if (apo_invert_shape(apo_shape_make_line(tangents[i]), inv_circle,
                             &res_shape) &&
            apo_shape_is_circle(&res_shape))
        {
            out[*n] = res_shape.circle;
            *n += 1;
        }
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  7. apo_solve_lll -- three lines                                          */
/* ------------------------------------------------------------------------- */

int apo_solve_lll(apo_line l1, apo_line l2, apo_line l3,
                   apo_circle *out, int *n)
{
    /*
      situations:
      0: all lines are parallel (no solutions)
      3: lines 2 and 3 are parallel
      5: lines 1 and 3 are parallel
      6: lines 1 and 2 are parallel
      7: none of the lines are parallel (4 solutions)
    */
    int situation;
    apo_line ab1[4], ab2[4], ab3[4];
    int nb1, nb2, nb3;
    apo_point centers[64];
    int nc;
    apo_point ips_buf[4];
    int ips_n;

    *n = 0;
    situation = 0;

    nb1 = 0; nb2 = 0; nb3 = 0;

    if (apo_is_intersecting_lines(l1, l2, 0)) situation += 1;
    if (apo_is_intersecting_lines(l1, l3, 0)) situation += 2;
    if (apo_is_intersecting_lines(l2, l3, 0)) situation += 4;

    if (situation == 3 || situation == 5 || situation == 7)
    {
        apo_angle_bisectors(l1, l2, ab1, &nb1);
    }
    if (situation == 3 || situation == 6 || situation == 7)
    {
        apo_angle_bisectors(l1, l3, ab2, &nb2);
    }
    if (situation == 5 || situation == 6)
    {
        apo_angle_bisectors(l2, l3, ab3, &nb3);
    }

    nc = 0;

    if (situation == 3 || situation == 7)
    {
        int i1, i2;

        for (i1 = 0; i1 < nb1; i1++)
        {
            for (i2 = 0; i2 < nb2; i2++)
            {
                ips_n = 0;
                apo_intersect_lines(ab1[i1], ab2[i2], 0, ips_buf, &ips_n);
                if (ips_n > 0)
                {
                    int ci;
                    for (ci = 0; ci < ips_n; ci++)
                    {
                        centers[nc] = ips_buf[ci];
                        nc++;
                    }
                }
            }
        }
    }
    else if (situation == 5)
    {
        int i1, i2;

        for (i1 = 0; i1 < nb1; i1++)
        {
            for (i2 = 0; i2 < nb3; i2++)
            {
                ips_n = 0;
                apo_intersect_lines(ab1[i1], ab3[i2], 0, ips_buf, &ips_n);
                if (ips_n > 0)
                {
                    int ci;
                    for (ci = 0; ci < ips_n; ci++)
                    {
                        centers[nc] = ips_buf[ci];
                        nc++;
                    }
                }
            }
        }
    }
    else if (situation == 6)
    {
        int i1, i2;

        for (i1 = 0; i1 < nb2; i1++)
        {
            for (i2 = 0; i2 < nb3; i2++)
            {
                ips_n = 0;
                apo_intersect_lines(ab2[i1], ab3[i2], 0, ips_buf, &ips_n);
                if (ips_n > 0)
                {
                    int ci;
                    for (ci = 0; ci < ips_n; ci++)
                    {
                        centers[nc] = ips_buf[ci];
                        nc++;
                    }
                }
            }
        }
    }

    /* situation 0: all parallel -> no solutions */
    /* create circles from centers */
    {
        int ci;
        for (ci = 0; ci < nc; ci++)
        {
            double radius;
            radius = apo_line_dist_to_point(l1, centers[ci], 0);
            out[*n] = apo_circle_make_cr(centers[ci], radius);
            *n += 1;
        }
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  8. apo_solve_llc -- two lines, one circle                                */
/* ------------------------------------------------------------------------- */

int apo_solve_llc(apo_line l1, apo_line l2, apo_circle c,
                   apo_circle *out, int *n)
{
    apo_line par1a, par1b, par2a, par2b;
    int n1, n2;
    apo_circle buf_all[64];
    int buf_n;

    *n = 0;

    n1 = 0;
    apo_line_offset(l1, c.radius, APO_SIDE_BOTH, &par1a, &par1b, &n1);

    n2 = 0;
    apo_line_offset(l2, c.radius, APO_SIDE_BOTH, &par2a, &par2b, &n2);

    if (n1 < 2 || n2 < 2)
    {
        return 0;
    }

    buf_n = 0;

    /* 4 combinations of offset lines + circle center as point */
    {
        apo_circle pll_buf[16];
        int pll_n, ci;

        /* Combination 1: par1a + par2a */
        pll_n = 0;
        apo_solve_pll(c.center, par1a, par2a, pll_buf, &pll_n);
        for (ci = 0; ci < pll_n; ci++) { buf_all[buf_n] = pll_buf[ci]; buf_n++; }

        /* Combination 2: par1a + par2b */
        pll_n = 0;
        apo_solve_pll(c.center, par1a, par2b, pll_buf, &pll_n);
        for (ci = 0; ci < pll_n; ci++) { buf_all[buf_n] = pll_buf[ci]; buf_n++; }

        /* Combination 3: par1b + par2a */
        pll_n = 0;
        apo_solve_pll(c.center, par1b, par2a, pll_buf, &pll_n);
        for (ci = 0; ci < pll_n; ci++) { buf_all[buf_n] = pll_buf[ci]; buf_n++; }

        /* Combination 4: par1b + par2b */
        pll_n = 0;
        apo_solve_pll(c.center, par1b, par2b, pll_buf, &pll_n);
        for (ci = 0; ci < pll_n; ci++) { buf_all[buf_n] = pll_buf[ci]; buf_n++; }
    }

    /* Adjust radii */
    {
        int ci;
        for (ci = 0; ci < buf_n; ci++)
        {
            apo_circle obj;

            obj = buf_all[ci];

            /* Try r + ref_radius */
            {
                apo_circle obj1;
                double d1;

                obj1 = obj;
                obj1.radius = obj.radius + c.radius;

                d1 = apo_point_dist(obj1.center, c.center);
                if ((apo_fuzzy_eq(d1, obj1.radius + c.radius) ||
                     apo_fuzzy_eq(d1, fabs(obj1.radius - c.radius))) &&
                    apo_fuzzy_eq(apo_line_dist_to_point(l1, obj1.center, 0),
                                 obj1.radius) &&
                    apo_fuzzy_eq(apo_line_dist_to_point(l2, obj1.center, 0),
                                 obj1.radius))
                {
                    out[*n] = obj1;
                    *n += 1;
                }
            }

            /* Try |r - ref_radius| */
            {
                apo_circle obj2;
                double d2;

                obj2 = obj;
                obj2.radius = fabs(obj.radius - c.radius);

                d2 = apo_point_dist(obj2.center, c.center);
                if ((apo_fuzzy_eq(d2, obj2.radius + c.radius) ||
                     apo_fuzzy_eq(d2, fabs(obj2.radius - c.radius))) &&
                    apo_fuzzy_eq(apo_line_dist_to_point(l1, obj2.center, 0),
                                 obj2.radius) &&
                    apo_fuzzy_eq(apo_line_dist_to_point(l2, obj2.center, 0),
                                 obj2.radius))
                {
                    out[*n] = obj2;
                    *n += 1;
                }
            }
        }
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  9. apo_solve_lcc -- one line, two circles                                */
/* ------------------------------------------------------------------------- */

static void lcc_solve_inner(apo_line line, apo_circle c1, apo_circle c2,
                             apo_circle *out, int *n)
{
    apo_line par_a, par_b;
    int n_par;
    apo_circle c2_expanded, c2_reduced;
    apo_circle buf_all[64];
    int buf_n;

    *n = 0;

    n_par = 0;
    apo_line_offset(line, c1.radius, APO_SIDE_BOTH, &par_a, &par_b, &n_par);

    if (n_par < 2)
    {
        return;
    }

    buf_n = 0;

    /* Prepare the adjusted circle2 */
    c2_expanded = c2;
    c2_expanded.radius = c2.radius + c1.radius;

    c2_reduced = c2;
    if (apo_fuzzy_eq(c1.radius, c2.radius))
    {
        c2_reduced.center = c2.center;
        c2_reduced.radius = 0.0;
    }
    else
    {
        c2_reduced.radius = fabs(c2.radius - c1.radius);
    }

    /* 4 combinations via PLC solver */
    {
        int ci;
        apo_circle plc_buf[16];
        int plc_n;

        /* comb 1: par_a + c2_expanded */
        plc_n = 0;
        apo_solve_plc(c1.center, par_a, c2_expanded, plc_buf, &plc_n);
        for (ci = 0; ci < plc_n; ci++) { buf_all[buf_n] = plc_buf[ci]; buf_n++; }

        /* comb 2: par_a + c2_reduced */
        plc_n = 0;
        apo_solve_plc(c1.center, par_a, c2_reduced, plc_buf, &plc_n);
        for (ci = 0; ci < plc_n; ci++) { buf_all[buf_n] = plc_buf[ci]; buf_n++; }

        /* comb 3: par_b + c2_expanded */
        plc_n = 0;
        apo_solve_plc(c1.center, par_b, c2_expanded, plc_buf, &plc_n);
        for (ci = 0; ci < plc_n; ci++) { buf_all[buf_n] = plc_buf[ci]; buf_n++; }

        /* comb 4: par_b + c2_reduced */
        plc_n = 0;
        apo_solve_plc(c1.center, par_b, c2_reduced, plc_buf, &plc_n);
        for (ci = 0; ci < plc_n; ci++) { buf_all[buf_n] = plc_buf[ci]; buf_n++; }
    }

    /* Adjust radii */
    {
        int ci;
        for (ci = 0; ci < buf_n; ci++)
        {
            apo_circle obj;
            apo_circle obj1, obj2;
            double obj1c1, obj1c2, obj2c1, obj2c2;

            obj = buf_all[ci];

            obj1 = obj;
            obj1.radius = obj.radius + c1.radius;

            obj1c1 = apo_point_dist(obj1.center, c1.center);
            obj1c2 = apo_point_dist(obj1.center, c2.center);
            if ((apo_fuzzy_eq(obj1c1, c1.radius + obj1.radius) ||
                 apo_fuzzy_eq(obj1c1, fabs(c1.radius - obj1.radius))) &&
                (apo_fuzzy_eq(obj1c2, c2.radius + obj1.radius) ||
                 apo_fuzzy_eq(obj1c2, fabs(c2.radius - obj1.radius))) &&
                apo_fuzzy_eq(apo_line_dist_to_point(line, obj1.center, 0),
                             obj1.radius))
            {
                out[*n] = obj1;
                *n += 1;
            }

            obj2 = obj;
            obj2.radius = fabs(obj.radius - c1.radius);

            obj2c1 = apo_point_dist(obj2.center, c1.center);
            obj2c2 = apo_point_dist(obj2.center, c2.center);
            if ((apo_fuzzy_eq(obj2c1, c1.radius + obj2.radius) ||
                 apo_fuzzy_eq(obj2c1, fabs(c1.radius - obj2.radius))) &&
                (apo_fuzzy_eq(obj2c2, c2.radius + obj2.radius) ||
                 apo_fuzzy_eq(obj2c2, fabs(c2.radius - obj2.radius))) &&
                apo_fuzzy_eq(apo_line_dist_to_point(line, obj2.center, 0),
                             obj2.radius))
            {
                out[*n] = obj2;
                *n += 1;
            }
        }
    }
}

int apo_solve_lcc(apo_line l, apo_circle c1, apo_circle c2,
                   apo_circle *out, int *n)
{
    *n = 0;

    if (c1.radius > c2.radius)
    {
        lcc_solve_inner(l, c2, c1, out, n);
    }
    else
    {
        lcc_solve_inner(l, c1, c2, out, n);
    }

    return *n;
}

/* ------------------------------------------------------------------------- */
/*  10. apo_solve_ccc -- three circles (most complex)                        */
/* ------------------------------------------------------------------------- */

int apo_solve_ccc(apo_circle c1, apo_circle c2, apo_circle c3,
                   apo_circle *out, int *n)
{
    apo_circle circle1, circle2, circle3;
    int real_locus;
    double r_diff;
    apo_circle locus;
    int equal_radii;

    *n = 0;

    circle1 = c1;
    circle2 = c2;
    circle3 = c3;
    real_locus = 0;
    r_diff = 0.0;

    /* ---- special case: at least two circles are concentric ---- */
    if (apo_point_eq_fuzzy(c1.center, c2.center))
    {
        if (apo_point_eq_fuzzy(c1.center, c3.center))
        {
            return 0; /* three concentric circles -- no solution */
        }
        r_diff = c1.radius - c2.radius;
        locus = c1;
        circle1 = c3;
        real_locus = 1;
    }
    else if (apo_point_eq_fuzzy(c1.center, c3.center))
    {
        if (apo_point_eq_fuzzy(c1.center, c2.center))
        {
            return 0;
        }
        r_diff = c1.radius - c3.radius;
        locus = c1;
        circle1 = c2;
        real_locus = 1;
    }
    else if (apo_point_eq_fuzzy(c2.center, c3.center))
    {
        if (apo_point_eq_fuzzy(c2.center, c1.center))
        {
            return 0;
        }
        r_diff = c2.radius - c3.radius;
        locus = c2;
        circle1 = c1;
        real_locus = 1;
    }

    if (real_locus)
    {
        apo_point ips[8];
        int n_ips;

        if (is_nan(r_diff)) return 0;
        if (apo_fuzzy_eq(r_diff, 0.0)) return 0;

        locus.radius = locus.radius - r_diff / 2.0;
        circle1.radius = circle1.radius + fabs(r_diff / 2.0);

        n_ips = 0;
        apo_intersect_circles(locus, circle1, 1, ips, &n_ips);

        circle1.radius = circle1.radius - fabs(r_diff);

        if (circle1.radius > 0.0)
        {
            apo_point lips[8];
            int n_lips;
            int i;

            n_lips = 0;
            apo_intersect_circles(locus, circle1, 1, lips, &n_lips);

            for (i = 0; i < n_lips; i++)
            {
                ips[n_ips] = lips[i];
                n_ips++;
            }
        }

        if (n_ips == 0) return 0;

        {
            int i;
            for (i = 0; i < n_ips; i++)
            {
                out[*n] = apo_circle_make_cr(ips[i], fabs(r_diff / 2.0));
                *n += 1;
            }
        }

        apo_dedup_circles(out, n);
        return *n;
    }

    /* ---- special case: three circles of equal size ---- */
    equal_radii = apo_fuzzy_eq(c1.radius, c2.radius) &&
                  apo_fuzzy_eq(c1.radius, c3.radius);

    if (equal_radii)
    {
        apo_circle sol;
        sol = apo_circle_make_from_3_points(c1.center, c2.center, c3.center);
        if (sol.center.valid)
        {
            apo_circle sol1, sol2;
            sol1 = sol;
            sol1.radius = sol.radius + c1.radius;
            sol2 = sol;
            sol2.radius = fabs(sol.radius - c1.radius);
            out[*n] = sol1; *n += 1;
            out[*n] = sol2; *n += 1;
        }
        return *n;
    }

    /* Ensure circle1 is the smallest */
    {
        if (c2.radius <= c1.radius && c2.radius <= c3.radius)
        {
            circle1 = c2;
            circle2 = c1;
            circle3 = c3;
        }
        else if (c3.radius <= c1.radius && c3.radius <= c2.radius)
        {
            circle1 = c3;
            circle2 = c1;
            circle3 = c2;
        }
        else
        {
            circle1 = c1;
            circle2 = c2;
            circle3 = c3;
        }
    }

    /* ---- special case: three circles intersect in one point ---- */
    {
        apo_point common_ip;
        common_ip = apo_common_intersection_3_circles(circle1, circle2,
                                                       circle3);
        if (common_ip.valid)
        {
            apo_shape inv_circle;
            apo_shape inv[4];
            int inv_n;

            inv_circle = apo_shape_make_circle(
                             apo_circle_make_cr(common_ip, 10.0));

            inv_n = 0;
            {
                apo_shape s1, s2, s3;
                if (apo_invert_shape(apo_shape_make_circle(circle1),
                                     inv_circle, &s1) &&
                    apo_invert_shape(apo_shape_make_circle(circle2),
                                     inv_circle, &s2) &&
                    apo_invert_shape(apo_shape_make_circle(circle3),
                                     inv_circle, &s3))
                {
                    inv[0] = s1; inv[1] = s2; inv[2] = s3; inv_n = 3;
                }
            }

            if (inv_n == 3 &&
                apo_shape_is_line(&inv[0]) &&
                apo_shape_is_line(&inv[1]) &&
                apo_shape_is_line(&inv[2]))
            {
                apo_circle sol_buf[16];
                int sol_n;
                int i2;

                sol_n = 0;
                apo_solve_shapes(inv[0], inv[1], inv[2], sol_buf, &sol_n);

                for (i2 = 0; i2 < sol_n; i2++)
                {
                    apo_shape res_shape;
                    if (apo_invert_shape(
                            apo_shape_make_circle(sol_buf[i2]),
                            inv_circle, &res_shape) &&
                        apo_shape_is_circle(&res_shape))
                    {
                        out[*n] = res_shape.circle;
                        *n += 1;
                    }
                }
            }

            return *n;
        }
    }

    /* ---- special case: each circle intersects the other two,
           at least one pair intersects in two points ---- */
    {
        apo_point ips12[4], ips13[4], ips23[4];
        int n12, n13, n23;

        n12 = 0;
        apo_intersect_circles(circle1, circle2, 1, ips12, &n12);
        n13 = 0;
        apo_intersect_circles(circle1, circle3, 1, ips13, &n13);
        n23 = 0;
        apo_intersect_circles(circle2, circle3, 1, ips23, &n23);

        if (n12 > 0 && n13 > 0 && n23 > 0 &&
            (n12 == 2 || n13 == 2 || n23 == 2))
        {
            apo_circle inv_circles[8];
            int n_inv;
            int i;

            n_inv = 0;

            if (n12 == 2)
            {
                double r;
                r = apo_point_dist(ips12[0], ips12[1]);
                inv_circles[n_inv] = apo_circle_make_cr(ips12[0], r);
                n_inv++;
                inv_circles[n_inv] = apo_circle_make_cr(ips12[1], r);
                n_inv++;
            }
            if (n13 == 2)
            {
                double r;
                r = apo_point_dist(ips13[0], ips13[1]);
                inv_circles[n_inv] = apo_circle_make_cr(ips13[0], r);
                n_inv++;
                inv_circles[n_inv] = apo_circle_make_cr(ips13[1], r);
                n_inv++;
            }
            if (n23 == 2)
            {
                double r;
                r = apo_point_dist(ips23[0], ips23[1]);
                inv_circles[n_inv] = apo_circle_make_cr(ips23[0], r);
                n_inv++;
                inv_circles[n_inv] = apo_circle_make_cr(ips23[1], r);
                n_inv++;
            }

            for (i = 0; i < n_inv; i++)
            {
                apo_shape c1_inv, c2_inv, c3_inv;
                apo_shape inv_s;

                inv_s = apo_shape_make_circle(inv_circles[i]);

                if (apo_invert_shape(apo_shape_make_circle(circle1),
                                     inv_s, &c1_inv) &&
                    apo_invert_shape(apo_shape_make_circle(circle2),
                                     inv_s, &c2_inv) &&
                    apo_invert_shape(apo_shape_make_circle(circle3),
                                     inv_s, &c3_inv))
                {
                    apo_circle sol_buf[16];
                    int sol_n;
                    int i3;

                    sol_n = 0;
                    apo_solve_shapes(c1_inv, c2_inv, c3_inv,
                                     sol_buf, &sol_n);

                    for (i3 = 0; i3 < sol_n; i3++)
                    {
                        apo_shape res_shape;
                        if (apo_invert_shape(
                                apo_shape_make_circle(sol_buf[i3]),
                                inv_s, &res_shape) &&
                            apo_shape_is_circle(&res_shape))
                        {
                            out[*n] = res_shape.circle;
                            *n += 1;
                        }
                    }
                }
            }

            apo_dedup_circles(out, n);
            return *n;
        }
    }

    /* ---- general case: power center + similarity axes + poles ---- */
    {
        apo_point power_center;
        apo_line axes[8];
        int n_axes;
        int i;

        power_center = apo_power_center(circle1, circle2, circle3);
        if (!power_center.valid)
        {
            return 0;
        }

        n_axes = 0;
        apo_similarity_axes(circle1, circle2, circle3, axes, &n_axes);

        for (i = 0; i < n_axes; i++)
        {
            apo_point pole1, pole2, pole3;
            apo_line ray1, ray2, ray3;
            apo_point ips1[4], ips2[4], ips3[4];
            int n1, n2, n3;
            apo_point p, pp, q, qq, r, rr;
            int got_points;

            pole1 = apo_pole(circle1, axes[i]);
            pole2 = apo_pole(circle2, axes[i]);
            pole3 = apo_pole(circle3, axes[i]);

            if (!pole1.valid || !pole2.valid || !pole3.valid)
            {
                continue;
            }

            ray1 = apo_line_make(power_center, pole1);
            ray2 = apo_line_make(power_center, pole2);
            ray3 = apo_line_make(power_center, pole3);

            n1 = 0;
            apo_intersect_line_circle(ray1, circle1, 0, ips1, &n1);
            n2 = 0;
            apo_intersect_line_circle(ray2, circle2, 0, ips2, &n2);
            n3 = 0;
            apo_intersect_line_circle(ray3, circle3, 0, ips3, &n3);

            got_points = 0;

            if (apo_circle_contains_point(circle1, power_center) ||
                apo_circle_contains_point(circle2, power_center) ||
                apo_circle_contains_point(circle3, power_center))
            {
                apo_point right_ips[8], left_ips[8];
                int right_n, left_n;

                classify_ips_by_side(ips1, n1, axes[i],
                                     right_ips, &right_n,
                                     left_ips, &left_n);
                classify_ips_by_side(ips2, n2, axes[i],
                                     right_ips, &right_n,
                                     left_ips, &left_n);
                classify_ips_by_side(ips3, n3, axes[i],
                                     right_ips, &right_n,
                                     left_ips, &left_n);

                if (right_n == 3 && left_n == 3)
                {
                    p  = right_ips[0];
                    q  = right_ips[1];
                    r  = right_ips[2];
                    pp = left_ips[0];
                    qq = left_ips[1];
                    rr = left_ips[2];
                    got_points = 1;
                }
            }

            if (!got_points)
            {
                apo_point tmp;

                /* Sort each intersection pair by distance to power center.
                   Only 2 elements, so simple compare-and-swap suffices. */
                if (n1 == 2 &&
                    apo_point_dist(ips1[0], power_center) >
                    apo_point_dist(ips1[1], power_center))
                {
                    tmp = ips1[0]; ips1[0] = ips1[1]; ips1[1] = tmp;
                }
                if (n2 == 2 &&
                    apo_point_dist(ips2[0], power_center) >
                    apo_point_dist(ips2[1], power_center))
                {
                    tmp = ips2[0]; ips2[0] = ips2[1]; ips2[1] = tmp;
                }
                if (n3 == 2 &&
                    apo_point_dist(ips3[0], power_center) >
                    apo_point_dist(ips3[1], power_center))
                {
                    tmp = ips3[0]; ips3[0] = ips3[1]; ips3[1] = tmp;
                }

                if (n1 != 2 || n2 != 2 || n3 != 2)
                {
                    continue;
                }

                /* alpha: + */
                if (i == 0 || i == 3) { p = ips1[0]; pp = ips1[1]; }
                else                  { p = ips1[1]; pp = ips1[0]; }

                /* beta: + */
                if (i == 0 || i == 2) { q = ips2[0]; qq = ips2[1]; }
                else                  { q = ips2[1]; qq = ips2[0]; }

                /* gamma: + */
                if (i == 0 || i == 1) { r = ips3[0]; rr = ips3[1]; }
                else                  { r = ips3[1]; rr = ips3[0]; }
            }

            out[*n] = apo_circle_make_from_3_points(p, q, r);
            *n += 1;
            out[*n] = apo_circle_make_from_3_points(pp, qq, rr);
            *n += 1;
        }
    }

    /* ---- CCC-alt + verify (both stubs in original) ---- */
    {
        apo_circle alt_buf[16];
        int alt_n;

        alt_n = 0;
        get_solutions_ccc_alt(c1, c2, c3, alt_buf, &alt_n);

        {
            int i;
            for (i = 0; i < alt_n; i++)
            {
                out[*n] = alt_buf[i];
                *n += 1;
            }
        }
    }

    apo_dedup_circles(out, n);
    verify_circles(out, n, c1, c2, c3);

    return *n;
}

/* ========================================================================= */
/*  Master dispatcher                                                        */
/* ========================================================================= */

int apo_solve_shapes(apo_shape s1, apo_shape s2, apo_shape s3,
                      apo_circle *solutions, int *n)
{
    apo_shape *shapes[3];
    int counts[3]; /* index 0=point, 1=line, 2=circle */
    int i;

    shapes[0] = &s1;
    shapes[1] = &s2;
    shapes[2] = &s3;

    counts[0] = 0;
    counts[1] = 0;
    counts[2] = 0;

    for (i = 0; i < 3; i++)
    {
        if (apo_shape_is_point(shapes[i]))   counts[0]++;
        else if (apo_shape_is_line(shapes[i]))  counts[1]++;
        else if (apo_shape_is_circle(shapes[i])) counts[2]++;
    }

    /* Extract the shapes for dispatch */
    {
        apo_point pts[3];
        apo_line  lns[3];
        apo_circle cirs[3];
        int pi, li, ci;

        pi = 0; li = 0; ci = 0;

        for (i = 0; i < 3; i++)
        {
            if (apo_shape_is_point(shapes[i]))
            {
                pts[pi] = shapes[i]->point;
                pi++;
            }
            else if (apo_shape_is_line(shapes[i]))
            {
                lns[li] = shapes[i]->line;
                li++;
            }
            else if (apo_shape_is_circle(shapes[i]))
            {
                cirs[ci] = shapes[i]->circle;
                ci++;
            }
        }

        *n = 0;

        /* 3 points */
        if (counts[0] == 3)
        {
            return apo_solve_ppp(pts[0], pts[1], pts[2], solutions, n);
        }
        /* 2 points + 1 circle */
        else if (counts[0] == 2 && counts[2] == 1)
        {
            return apo_solve_ppc(pts[0], pts[1], cirs[0], solutions, n);
        }
        /* 2 points + 1 line */
        else if (counts[0] == 2 && counts[1] == 1)
        {
            return apo_solve_ppl(pts[0], pts[1], lns[0], solutions, n);
        }
        /* 1 point + 2 circles */
        else if (counts[0] == 1 && counts[2] == 2)
        {
            return apo_solve_pcc(pts[0], cirs[0], cirs[1], solutions, n);
        }
        /* 1 point + 2 lines */
        else if (counts[0] == 1 && counts[1] == 2)
        {
            return apo_solve_pll(pts[0], lns[0], lns[1], solutions, n);
        }
        /* 1 point + 1 line + 1 circle */
        else if (counts[0] == 1 && counts[1] == 1 && counts[2] == 1)
        {
            return apo_solve_plc(pts[0], lns[0], cirs[0], solutions, n);
        }
        /* 3 lines */
        else if (counts[1] == 3)
        {
            return apo_solve_lll(lns[0], lns[1], lns[2], solutions, n);
        }
        /* 2 lines + 1 circle */
        else if (counts[1] == 2 && counts[2] == 1)
        {
            return apo_solve_llc(lns[0], lns[1], cirs[0], solutions, n);
        }
        /* 1 line + 2 circles */
        else if (counts[1] == 1 && counts[2] == 2)
        {
            return apo_solve_lcc(lns[0], cirs[0], cirs[1], solutions, n);
        }
        /* 3 circles */
        else if (counts[2] == 3)
        {
            return apo_solve_ccc(cirs[0], cirs[1], cirs[2], solutions, n);
        }
    }

    return 0;
}

/* ========================================================================= */
/*  C API wrappers                                                           */
/* ========================================================================= */

apo_t *apo_init(void)
{
    apo_t *apo;

    apo = (apo_t *)malloc(sizeof(apo_t));
    if (!apo)
    {
        return NULL;
    }

    apo_shape_array_init(&apo->objects);
    return apo;
}

void apo_destroy(apo_t *apo)
{
    if (apo)
    {
        apo_shape_array_free(&apo->objects);
        free(apo);
    }
}

apo_error_t apo_clear(apo_t *apo)
{
    if (!apo) return APO_ERROR_NULL_POINTER;

    apo_shape_array_free(&apo->objects);
    apo_shape_array_init(&apo->objects);
    return APO_OK;
}

apo_error_t apo_add_point(apo_t *apo, const apo_point *p)
{
    if (!apo || !p) return APO_ERROR_NULL_POINTER;
    if (apo->objects.size >= 3) return APO_ERROR_FULL;
    if (!p->valid) return APO_ERROR_INVALID_ARGUMENT;

    apo_shape_array_push(&apo->objects, apo_shape_make_point(*p));
    return APO_OK;
}

apo_error_t apo_add_line(apo_t *apo, const apo_line *l)
{
    if (!apo || !l) return APO_ERROR_NULL_POINTER;
    if (apo->objects.size >= 3) return APO_ERROR_FULL;

    apo_shape_array_push(&apo->objects, apo_shape_make_line(*l));
    return APO_OK;
}

apo_error_t apo_add_circle(apo_t *apo, const apo_circle *c)
{
    if (!apo || !c) return APO_ERROR_NULL_POINTER;
    if (apo->objects.size >= 3) return APO_ERROR_FULL;

    apo_shape_array_push(&apo->objects, apo_shape_make_circle(*c));
    return APO_OK;
}

unsigned int apo_get_count(const apo_t *apo)
{
    if (!apo) return 0;
    return (unsigned int)apo->objects.size;
}

apo_error_t apo_solve(const apo_t *apo, apo_solution_t **solution)
{
    apo_circle sol_buf[64];
    int n_sol;
    int i;

    if (!apo || !solution) return APO_ERROR_NULL_POINTER;
    if (apo->objects.size != 3) return APO_ERROR_INSUFFICIENT;

    *solution = (apo_solution_t *)malloc(sizeof(apo_solution_t));
    if (!*solution)
    {
        return APO_ERROR_NO_SOLUTION;
    }

    apo_circle_array_init(&(*solution)->circles);

    n_sol = 0;
    apo_solve_shapes(apo->objects.data[0],
                      apo->objects.data[1],
                      apo->objects.data[2],
                      sol_buf, &n_sol);

    if (n_sol == 0)
    {
        apo_circle_array_free(&(*solution)->circles);
        free(*solution);
        *solution = NULL;
        return APO_ERROR_NO_SOLUTION;
    }

    for (i = 0; i < n_sol; i++)
    {
        if (sol_buf[i].center.valid)
        {
            apo_circle_array_push(&(*solution)->circles, sol_buf[i]);
        }
    }

    return APO_OK;
}

void apo_solution_destroy(apo_solution_t *solution)
{
    if (solution)
    {
        apo_circle_array_free(&solution->circles);
        free(solution);
    }
}

apo_error_t apo_solution_get_count(const apo_solution_t *solution,
                                    unsigned int *count)
{
    if (!solution || !count) return APO_ERROR_NULL_POINTER;
    *count = (unsigned int)solution->circles.size;
    return APO_OK;
}

const apo_circle *apo_solution_get_circle(const apo_solution_t *solution,
                                           unsigned int idx)
{
    if (!solution) return NULL;
    if ((int)idx >= solution->circles.size) return NULL;

    return &solution->circles.data[idx];
}

const char *apo_version(void)
{
    return "1.0.0";
}
