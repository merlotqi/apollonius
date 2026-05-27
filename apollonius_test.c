#include "apollonius.h"

#include <stdio.h>

#define APO_INIT             \
    apo_t* apo = apo_init(); \
    if (!apo) return;

#define APO_SOLVE                                                                                        \
    apo_solution_t* solution = NULL;                                                                     \
    {                                                                                                    \
        apo_error_t err = apo_solve(apo, &solution);                                                     \
        if (err != APO_OK || !solution) {                                                                \
            apo_destroy(apo);                                                                            \
            return;                                                                                      \
        }                                                                                                \
    }                                                                                                    \
    {                                                                                                    \
        unsigned int size;                                                                               \
        unsigned int i;                                                                                  \
        apo_solution_get_count(solution, &size);                                                         \
        printf("solution size is : %u\n", size);                                                         \
        for (i = 0; i < size; ++i) {                                                                     \
            const apo_circle* c = apo_solution_get_circle(solution, i);                                  \
            if (c) {                                                                                     \
                printf("circle %u is (%f, %f), radius is %f\n", i, c->center.x, c->center.y, c->radius); \
            }                                                                                            \
        }                                                                                                \
    }                                                                                                    \
    apo_solution_destroy(solution);                                                                      \
    apo_destroy(apo);

void test_ppp() {
    {
        apo_point p1, p2, p3;
        APO_INIT
        p1 = apo_point_make(0, 0);
        p2 = apo_point_make(5, 5);
        p3 = apo_point_make(10, 0);
        apo_add_point(apo, &p1);
        apo_add_point(apo, &p2);
        apo_add_point(apo, &p3);
        APO_SOLVE
    }

    {
        apo_point p;
        APO_INIT
        p = apo_point_make(0, 0);
        apo_add_point(apo, &p);
        apo_add_point(apo, &p);
        apo_add_point(apo, &p);
        APO_SOLVE
    }
}

void test_ppl() {
    apo_point p1, p2;
    apo_line l;
    APO_INIT
    p1 = apo_point_make(20, 50);
    p2 = apo_point_make(40, 50);
    l = apo_line_make_xy(10, 60, 50, 60);
    apo_add_point(apo, &p1);
    apo_add_point(apo, &p2);
    apo_add_line(apo, &l);
    APO_SOLVE
}

void test_ppc() {
    {
        apo_point p1, p2;
        apo_circle c;
        APO_INIT
        p1 = apo_point_make(30, 60);
        p2 = apo_point_make(50, 50);
        c = apo_circle_make(30, 40, 10);
        apo_add_point(apo, &p1);
        apo_add_point(apo, &p2);
        apo_add_circle(apo, &c);
        APO_SOLVE
    }
}

void test_lll() {
    apo_line l1, l2, l3;
    APO_INIT
    l1 = apo_line_make_xy(0, 10, 10, 20);
    l2 = apo_line_make_xy(20, 20, 30, 10);
    l3 = apo_line_make_xy(10, 0, 20, 0);
    apo_add_line(apo, &l1);
    apo_add_line(apo, &l2);
    apo_add_line(apo, &l3);
    APO_SOLVE
}

void test_llc() {
    apo_circle c;
    apo_line l1, l2;
    APO_INIT
    c = apo_circle_make(30, 10, 10);
    l1 = apo_line_make_xy(10, 20, 20, 30);
    l2 = apo_line_make_xy(40, 30, 50, 20);
    apo_add_circle(apo, &c);
    apo_add_line(apo, &l1);
    apo_add_line(apo, &l2);
    APO_SOLVE
}

int main() {
    printf("=== PPP ===\n");
    test_ppp();
    printf("=== PPL ===\n");
    test_ppl();
    printf("=== PPC ===\n");
    test_ppc();
    printf("=== LLL ===\n");
    test_lll();
    printf("=== LLC ===\n");
    test_llc();
    return 0;
}
