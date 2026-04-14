print("Start!  " + str(cputime(subprocesses=True)))
A4 = CoxeterGroup(['A',4], implementation='coxeter3')   # for calculating KL polys
print("Initialized A4 group " +str(cputime(subprocesses=True)))
A4_words = [w.reduced_word() for w in A4]
#A4_words.sort()
print("Got A4 words " + str(cputime(subprocesses=True)))

R = parent(A4.kazhdan_lusztig_polynomial([],[]))
q = R.0
RL = LaurentPolynomialRing(ZZ, 'q')

def intersperse(lst, item):
    result = [item] * (len(lst) * 2 - 1)
    result[0::2] = lst
    return result

# warning: this may take a while
#A4KLmat = [[A4.kazhdan_lusztig_polynomial(y,x) for y in A4_words] for x in A4_words]
#A4KLmat = [[(A4.kazhdan_lusztig_polynomial(y,x))(q^2)*q^(len(x)-len(y)) for x in A4_words] for y in A4_words]
A4KLmat = [[RL(R(intersperse((A4.kazhdan_lusztig_polynomial(y,x)).list(),0))*q^(len(y)-len(x))) for x in A4_words] for y in A4_words]
print("Got non-parabolic KL matrix " + str(cputime(subprocesses=True)))

# renormalize
#q = parent(A4KLmat[0][0]).0

#A4KLmat_renorm = [[A4KLmat[i][j](q^2)*q^((len(A4_words[i])-len(A4_words[j]))) for j in range(len(A4_words))] for i in range(len(A4_words))] 
