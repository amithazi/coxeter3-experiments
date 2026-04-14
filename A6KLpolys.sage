print("Start!  " + str(cputime(subprocesses=True)))
A6 = CoxeterGroup(['A',6], implementation='coxeter3')   # for calculating KL polys
print("Initialized A6 group " +str(cputime(subprocesses=True)))
A6_words = [w.reduced_word() for w in A6]
A6_words.sort()
print("Got A6 words " + str(cputime(subprocesses=True)))

R = parent(A6.kazhdan_lusztig_polynomial([],[]))
q = R.0

def intersperse(lst, item):
    result = [item] * (len(lst) * 2 - 1)
    result[0::2] = lst
    return result

# warning: this may take a while
A6KLmat = [[R(intersperse((A6.kazhdan_lusztig_polynomial(y,x)).list(),0))*q^(len(x)-len(y)) for x in A6_words] for y in A6_words]
#A6KLmat = [[A6.kazhdan_lusztig_polynomial(y,x) for y in A6_words] for x in A6_words]
print("Got non-parabolic KL matrix " + str(cputime(subprocesses=True)))
