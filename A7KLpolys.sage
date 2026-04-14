print("Start!  " + str(cputime(subprocesses=True)))
A7 = CoxeterGroup(['A',7], implementation='coxeter3')   # for calculating KL polys
print("Initialized A7 group " +str(cputime(subprocesses=True)))
A7_words = [w.reduced_word() for w in A7]
A7_words.sort()
print("Got A7 words " + str(cputime(subprocesses=True)))

# warning: this may take a while
A7KLmat = [[A7.kazhdan_lusztig_polynomial(y,x) for y in A7_words] for x in A7_words]
print("Got non-parabolic KL matrix " + str(cputime(subprocesses=True)))
