from bisect import bisect_left

print("Start!  " + str(cputime(subprocesses=True)))
A5 = CoxeterGroup(['A',5], implementation='coxeter3')   # for calculating KL polys
print("Initialized A5 group " +str(cputime(subprocesses=True)))
A5_words = [w.reduced_word() for w in A5]
#A5_words.sort()
print("Got A5 words " + str(cputime(subprocesses=True)))

#D5_gens = [1,2,3,4,5]
#D5 = CoxeterGroup(['D',5], implementation='coxeter3')
#print("Initialized D5 group " +str(cputime(subprocesses=True)))
#D5toA5_dict = {1:1, 2:3, 3:4, 4:2, 5:5}
#D5_words = [[D5toA5_dict[i] for i in w.reduced_word()] for w in D5]
#print("Got D5 words " + str(cputime(subprocesses=True)))

#A5D5cosetreps_words = [w.reduced_word() for w in A5 if w.descents(side='left',index_set=D5_gens) == []]
#print("Got A5/D5 coset reps " + str(cputime(subprocesses=True)))

#A5D5cosets = []
#for y in A5D5cosetreps_words:
#    y_elem = A5(y)
#    p_indices = []
#    m_indices = []
#    for z in D5_words:
#        zy = (A5(z) * y_elem).reduced_word()
#        zy_index = bisect_left(A5_words, zy)
#        if len(z) % 2 == 0:
#            p_indices.append(zy_index)
#        else:
#            m_indices.append(zy_index)
#    A5D5cosets.append([p_indices,m_indices])
#print("Got A5/D5 cosets " + str(cputime(subprocesses=True)))

R = parent(A5.kazhdan_lusztig_polynomial([],[]))
q = R.0
RL = LaurentPolynomialRing(ZZ, 'q')

def intersperse(lst, item):
    result = [item] * (len(lst) * 2 - 1)
    result[0::2] = lst
    return result

# warning: this may take a while
#A5KLmat = [[(A5.kazhdan_lusztig_polynomial(y,x))(q^2)*q^(len(x)-len(y)) for x in A5_words] for y in A5_words]
A5KLmat = [[RL(R(intersperse((A5.kazhdan_lusztig_polynomial(y,x)).list(),0))*q^(len(y)-len(x))) for x in A5_words] for y in A5_words]
print("Got non-parabolic KL matrix " + str(cputime(subprocesses=True)))




#A5KLmat_renorm = [[A5KLmat[i][j](q^2)*q^((len(A5_words[i])-len(A5_words[j]))) for j in range(len(A5_words))] for i in range(len(A5_words))] 
