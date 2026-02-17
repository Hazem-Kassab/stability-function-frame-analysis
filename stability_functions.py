from math import *

#  x = ul = pi*sqrt(r), r = Pcr/Pe


def n(r):
    return pi*sqrt(r)/tan(pi*sqrt(r))


def s(r):
    return pi*sqrt(r)*(sin(pi*sqrt(r))-pi*sqrt(r)*cos(pi*sqrt(r)))/(2-2*cos(pi*sqrt(r))-pi*sqrt(r)*sin(pi*sqrt(r)))


def c(r):
    return (pi*sqrt(r)-sin(pi*sqrt(r)))/(sin(pi*sqrt(r))-pi*sqrt(r)*cos(pi*sqrt(r)))


def s_star(r):
    return 2*s(pi*sqrt(r))*(1 + c(pi*sqrt(r))) - pi*sqrt(r)**2


def s_bar(r):
    return s(pi*sqrt(r))*(1+c(pi*sqrt(r)))


def o(r):
    return pi*sqrt(r)/sin(pi*sqrt(r))


def m(r):
    ul = pi*sqrt(r)
    return 2*(1-cos(ul))/(ul*sin(ul))

# def critical_load_ratio(ul):
#     return (ul/pi)**2
