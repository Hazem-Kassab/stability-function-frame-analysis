import math

import numpy as np

import stability_functions as sf
from scipy.optimize import fsolve, bisect, newton
import matplotlib.pyplot as plt


def fixed_braced_frame(x, b_c):
    return sf.s(x) + 2 * b_c


def fixed_sway_frame(x, b_c):
    return sf.n(x) + 6 * b_c


def fixed_semi_rigid_frame(x, b_c, b_s):
    return 6*b_c + 6*sf.n(x)*b_s + sf.n(x)


def fixed_semi_rigid_frame_braced(x, b_c, b_s):
    return 2*b_c + 2*sf.s(x)*b_s + sf.s(x)


def frame_with_semi_rigid_base(x, b_c, b_s):
    c_s = b_s/b_c
    return (sf.n(x)**2 - sf.o(x)**2)*c_s + sf.n(x)*(6*b_s + 1) + 6*b_c


def frame_with_semi_rigid_base_2(x, b_c, s_c):
    return sf.n(x)**2 - sf.o(x)**2 + 6*sf.n(x)*b_c+(sf.n(x)+6*b_c)*s_c


def inf_storey_fixed_frame(x, b_c, b_s):
    return (sf.n(x)-sf.o(x))*(1+6*b_s)+3*b_c


def frame_with_semi_rigid_base_and_joints_sway(x, kc_ks1, kb_ks2, kb_kc):
    return 6*kb_kc + sf.n(x) * (1 + 6*kb_kc*kc_ks1 + 6*kb_ks2) + kc_ks1 * (sf.n(x)**2 - sf.o(x)**2)*(1 + 6*kb_ks2)


def frame_with_semi_rigid_base_and_joints_braced(x, kc_ks1, kb_ks2, kb_kc):
    return 2*kb_kc + sf.s(x) * (1 + 2*kb_kc*kc_ks1 + 2*kb_ks2) + kc_ks1 * sf.s(x)**2 * (1 - sf.c(x)**2)*(1 + 2*kb_ks2)


def my_func(x):
    return sf.n(x)**2 - sf.o(x)**2 + 6*sf.n(x)


def hinged_base_frame_sway(x, b_c, b_s):
    return 6*sf.n(x)*b_c + (sf.n(x)**2 - sf.o(x)**2)*(1+6*b_s)


def hinged_base_frame_braced(x, b_c, b_s):
    return 2*sf.s(x)*b_c + sf.s(x)**2*(1 - sf.c(x)**2)*(1+2*b_s)


def pinned_column_with_spring(x, s_c):
    return sf.s(x) * (1 - sf.c(x)) + s_c


def pinned_column_with_spring_2(x, s_c):
    return 2*sf.n(0.25*x) + s_c


def pinned_column_with_springs_3(x, c_s):
    x = math.pi * math.sqrt(x)
    return (math.cos(x) - 1) - c_s * (x*math.sin(x))


def pinned_column_with_springs_4(x, c_s):
    return sf.m(x) + 2 * c_s


# Example for finding the critical load of a frame with semi-rigid joints and infinite number of stories
kb_kc = [0.5, 1, 2, 4, 10, 25, 50, 100, 1e6]

ks_kb = [0.5*x for x in range(1, 51)]

for sb in ks_kb:
    r = fsolve(inf_storey_fixed_frame, x0=0.001, args=(1, 1/sb))[0]
    print(r)
