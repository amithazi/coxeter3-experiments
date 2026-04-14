# W is an affine Weyl group of type A
# returns [([1,2,3],v^3+v+v^-1)]

R.<v> = LaurentPolynomialRing(ZZ)

def deodhar_spher_defs(W, x):
    s = W.simple_reflections()
    n = len(s) - 1
    parabolic = [1..n]
    if len(x) > 0:
        (t,y) = (x[-1],x[:-1])
        y_defs = deodhar_spher_defs(W,y)
        answer=[]
        for (w,pol) in y_defs:
            cosetwt = (W(w)*W([t])).coset_representative(index_set=parabolic, side='left').reduced_word()
            if len(w)<len(cosetwt):
                answer.append((W(cosetwt),pol))
                answer.append((W(w),pol*v))
            elif len(w)>len(cosetwt):
                answer.append((W(cosetwt),pol))
                answer.append((W(w),pol*v^(-1)))
            else:
                answer.append((W(w),pol*(v^(-1)+v)))
        answer.sort() # sort lexicographically
        answer.sort(key=(lambda hw: len(hw[0]))) # sort by length
        i = 0
        while i < len(answer)-1:
            currentw = answer[i]
            nextw = answer[i+1]
            if currentw[0] == nextw[0]:
                answer[i:i+2] = [(currentw[0],currentw[1]+nextw[1])]
            i = i+1
        return answer
    else:
        return [(W.one(),v^0)]

def deodhar_antispher_defs(W, x):
    s = W.simple_reflections()
    n = len(s) - 1
    parabolic = [1..n]
    if len(x) > 0:
        (t,y) = (x[-1],x[:-1])
        y_defs = deodhar_antispher_defs(W,y)
        answer=[]
        for (w,pol) in y_defs:
            cosetwt = (W(w)*W([t])).coset_representative(index_set=parabolic, side='left').reduced_word()
            if len(w)<len(cosetwt):
                answer.append((W(cosetwt),pol))
                answer.append((W(w),pol*v))
            elif len(w)>len(cosetwt):
                answer.append((W(cosetwt),pol))
                answer.append((W(w),pol*v^(-1)))
        answer.sort() # sort lexicographically
        answer.sort(key=(lambda hw: len(hw[0]))) # sort by length
        i = 0
        while i < len(answer)-1:
            currentw = answer[i]
            nextw = answer[i+1]
            if currentw[0] == nextw[0]:
                answer[i:i+2] = [(currentw[0],currentw[1]+nextw[1])]
            i = i+1
        return answer
    else:
        return [(W.one(),v^0)]

def deodhar_defs(W, x):
    s = W.simple_reflections()
    n = len(s) - 1
    if len(x) > 0:
        (t,y) = (x[-1],x[:-1])
        y_defs = deodhar_defs(W,y)
        answer=[]
        for (subseq,w,pol) in y_defs:
            wt = (W(w)*W([t])).reduced_word()
            if len(w)<len(wt):
                answer.append((subseq+(1,),W(wt),pol))
                answer.append((subseq+(0,),W(w),pol*v))
            elif len(w)>len(wt):
                answer.append((subseq+(1,),W(wt),pol))
                answer.append((subseq+(0,),W(w),pol*v^(-1)))
            else: 
                return None
        answer.sort(key=(lambda hw: (hw[1],hw[2]))) # sort lexicographically
        answer.sort(key=(lambda hw: len(hw[1]))) # sort by length
#        i = 0
#        while i < len(answer)-1:
#            currentw = answer[i]
#            nextw = answer[i+1]
#            if currentw[0] == nextw[0]:
#                answer[i:i+2] = [currentw[0],currentw[1]+nextw[1])]
#            i = i+1
        return answer
    else:
        return [((),W.one(),v^0)]

def is_refl(t):
    if len(t)%2 == 0:
        return False
    while t.descents(side='left') == t.descents(side='right'):
        if len(t) == 1:
            return True
        t = t.apply_conjugation_by_simple_reflection(t.first_descent())
    return False

