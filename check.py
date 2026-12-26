"""Finite checks of (4), (8), and the branch inequality in Section 5 of PROOF.md."""
from functools import reduce, lru_cache
from itertools import product, combinations_with_replacement
from math import factorial
import numpy as np
from scipy.linalg import expm

pauli = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])
identity = np.eye(2)
basis = np.concatenate([pauli, -pauli]) / np.sqrt(2)
states = (identity + basis)/2
dual = identity/2 + 3*basis
configs = np.array(list(product(range(6),repeat=4)))
def kron(values):
    return reduce(np.kron,values)
Fp = np.array([kron(dual[c]) for c in configs])
Sp = np.array([kron(states[c]) for c in configs])

def word(code):
    return kron([identity if c=="I" else pauli["XYZ".index(c)] for c in code])

terms = [word("XYII")/4,word("IZXI")/3,-word("IIYZ")/6,word("YIIY")/10]
supports = [set((0,1)),set((1,2)),set((2,3)),set((0,3))]
H = sum(terms)
beta = 0.0006
q = 4*np.e*(1+3*np.sqrt(2))**2*beta
assert q < .25
assert np.linalg.norm(terms[0]@terms[1]-terms[1]@terms[0]) > .1
def labels(operator):
    a = np.einsum('sij,ji->s',Fp,operator)
    assert np.max(np.abs(a.imag)) < 1e-12
    return a.real.reshape((6,)*4)

G = expm(-beta*H)
Z = labels(G)
assert np.min(Z)>0
rho = np.einsum('s,sij->ij',Z.ravel(),Sp)/Z.sum()
err = np.linalg.norm(rho-G/G.trace())
print("q",q,"min Z",Z.min(),"trace reconstruction error",err)
assert err<1e-12

@lru_cache(None)
def moment_matrix(indices):
    if not indices:
        return np.eye(16)
    return sum(terms[a]@moment_matrix(indices[:i]+indices[i+1:]) for i,a in enumerate(indices))/len(indices)

@lru_cache(None)
def moment(indices):
    return labels(moment_matrix(indices))

def partitions(n):
    if n==0:
        yield []
        return
    for p in partitions(n-1):
        yield p+[[n-1]]
        for j in range(len(p)):
            yield p[:j]+[p[j]+[n-1]]+p[j+1:]

for x in range(4):
    ratio = Z/Z.mean(axis=x,keepdims=True) - 1
    approx = np.zeros_like(Z)
    total = 0.
    nodes = 0
    for n in range(1,6):
        for values in combinations_with_replacement(range(4),n):
            deriv = np.zeros_like(Z)
            for p in partitions(n):
                a,b=1.,0.
                for part in p:
                    obs = moment(tuple(values[i] for i in part))
                    avg = obs.mean(axis=x,keepdims=True)
                    delta=(obs-np.roll(obs,3,axis=x))/2
                    a,b=a*avg,b*avg+a*delta
                deriv += (-1)**(len(p)-1)*factorial(len(p)-1)*b
            assert np.max(np.abs(deriv.mean(axis=x)))<1e-10
            multiplicity = np.prod([factorial(values.count(i)) for i in set(values)])
            part = (-beta)**n*deriv/multiplicity
            approx += part
            region = set.union(*(supports[a] for a in values))
            total += len(region)*np.max(np.abs(part))
            nodes += 1
    err = np.max(np.abs(approx-ratio))
    print("site",x,"lists up to permutation",nodes,"conditional error",err,"weighted mass",total)
    assert err < 1e-12 and total<.5

# Test strong subadditivity and the resampling step at larger beta for a
# numerically visible signal. This test uses the exact one-site conditional.
Z = labels(expm(-0.03*H))
assert Z.min()>0
def entropy(p):
    values=np.linalg.eigvalsh(p)
    return -np.sum(values*np.log(values))
def Holevo(s):
    probabilities=s.sum(axis=(1,2))
    avg_B,avg_AB=np.zeros((2,2),complex),np.zeros((4,4),complex)
    value=0.
    for i,p in enumerate(probabilities):
        AB=sum(s[i,j,k]*np.kron(states[j],states[k]) for j,k in product(range(6),repeat=2))
        B=np.einsum('jk,kab->ab',s[i],states)
        avg_AB+=AB
        avg_B+=B
        value+=p*(entropy(B/p)-entropy(AB/p))
    return value+entropy(avg_AB)-entropy(avg_B)

dist=Z/Z.sum()
weight=dist.sum(axis=0)
ratio=6*dist/weight-1
lam=np.max(np.abs(ratio))
assert lam<1
def cmi_pair(law):
    return Holevo(law.sum(axis=1))
branch=weight*(1+ratio/lam)/6
assert np.max(np.abs(branch.sum(axis=0)-weight))<1e-13
left=cmi_pair(dist)
right=lam*cmi_pair(branch)
print('exact resampling CMI on a proper marginal',left,'<=',right)
assert left>0 and left<=right+1e-12
