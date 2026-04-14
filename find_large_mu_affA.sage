from sage.libs.coxeter3.coxeter import *
from math import prod

def wf_below_st_affA(n):
    W = CoxGroup(['A',n,1])
    def longest_element_A(gens):
        indices = sum(reversed([[(i)..(len(gens)-1)] for i in range(len(gens))]), start=[])
        return W(list(map(lambda i: gens[i], indices)))
    wf = longest_element_A([1..n])
#    prod(reversed([W([(i+1)..n]) for i in range(n)]), start=W([]))
    sh = W([1..(n-1)]+[n,(n-1)..1])
    th = W([0])*sh
    ta=[th]
    (i,j) = (1,n)
    while i+1 <= j-1:
        ta.append(W([i])*W([j])*ta[-1]*W([j])*W([i]))
        i = i+1
        j = j-1
    if n%2 == 0:
        k = n//2
        above_st = prod([prod([ta[i]]*(k-i), start=W([])) for i in range(len(ta))], start=W([]))
        below_st = above_st*wf
    else:
        k = (n//2) + 1
        wkhat = longest_element_A([1..(k-1)]) * longest_element_A([(k+1)..n])
        wfconj = longest_element_A([(k+1)..n] + [0..(k-1)])
        above_st = prod([prod([ta[i]]*(k-i), start=W([])) for i in range(len(ta))], start=W([])) * wkhat * wf
        below_st = above_st * wfconj
    return (wf, below_st)

def find_large_mu_affA(n):
    W = CoxGroup(['A',n,1])
    (wf,below_st) = wf_below_st_affA(n)
    if n%2 ==0:
        (x,y) = (wf,wf*below_st*W([0]))
    else:
        k = (n//2)+1
        (x,y) = (wf,wf*below_st*W([k]))
    mu = x.mu_coefficient(y)
    del W
    return (x,y,mu)
