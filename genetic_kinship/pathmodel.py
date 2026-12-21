"""Likelihoods for fixed paths of three to six people, with uncertain parental directions."""
from dataclasses import dataclass
from functools import lru_cache
from itertools import product, combinations
import numpy as np

from ._native import INTS, NUMS, forward
from .model import ERROR

ROUTES = ("parents", "full", "grand", "half")


def engine(tmp):
    return forward(tmp, "path", [INTS, INTS, NUMS, NUMS, INTS, NUMS])


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass(frozen=True)
class Path:
    arrows: str
    full: tuple
    pedigree: tuple

    @property
    def name(self):
        return self.arrows+"_"+"".join(map(str,self.full))

    def parents(self):
        """Express a three-person path in the role order used by the trio model."""
        if len(self.arrows) != 2:
            raise ValueError("Expected a three-person history")
        def role(index):
            return "ABC"[index] if index < 3 else f"U{index}"
        return {role(x): tuple(role(p) for p in pp) for x, pp in self.pedigree}

    def route(self,start):
        return {"RR":"grand","LL":"grand","RL":"parents",
                "LR":"full" if start in self.full else "half"}[self.arrows[start:start+2]]


@lru_cache(None)
def paths(n):
    require(3<=n<=6,"Unsupported path length")
    result = []
    for directions in product("RL",repeat=n-1):
        arrows = "".join(directions)
        forks = [i for i in range(n-2) if arrows[i:i+2]=="LR"]
        for flags in product((False,True),repeat=len(forks)):
            full = tuple(i for i,flag in zip(forks,flags) if flag)
            pp = {i:set() for i in range(n)}
            for i,d in enumerate(arrows):
                pp[i+(d=="R")].add(i+(d=="L"))
            for i in full:
                shared = pp[i]|pp[i+2]
                if len(shared)>2:
                    break
                if len(shared)==1:
                    shared.add(n+i)
                    pp[n+i] = set()
                pp[i],pp[i+2] = shared.copy(),shared.copy()
            else:
                if any((pp[i]==pp[i+2] and len(pp[i])==2)!=(i in full) for i in forks):
                    continue
                order = {}
                while len(order)<len(pp):
                    x = next((x for x in pp if x not in order and pp[x]<=order.keys()),None)
                    if x is None:
                        break
                    order[x] = tuple(sorted(pp[x]))
                if len(order)==len(pp):
                    result.append(Path(arrows,full,tuple(order.items())))
    return tuple(result)


def active_meioses(h):
    """A founder supplying only one gamete has exchangeable chromosome copies."""
    parents = dict(h.pedigree)
    return [(p, x) for x, pp in h.pedigree for p in pp
            if parents[p] or sum(p in q for q in parents.values()) > 1]


def states(h,n):
    """Every sampled chromosome carries a founder ID in each inheritance state."""
    active = active_meioses(h)
    state = np.arange(1<<len(active))
    copies = {}
    for x,pp in h.pedigree:
        a = np.tile([2*x,2*x+1],(len(state),1))
        for i,p in enumerate(pp):
            if (p,x) in active:
                bit = (state>>active.index((p,x)))&1
                a[:,i] = copies[p][state,bit]
            else:
                a[:,i] = copies[p][:,0]
        copies[x] = a
    return np.stack([copies[k] for k in range(n)],axis=1)


def parts(prefix,n):
    if len(prefix)==n:
        yield prefix
    else:
        for a in range(max(prefix,default=-1)+2):
            yield from parts(prefix+(a,),n)


def code(x):
    # Encode the equivalence relation between sampled founder copies.
    v = np.zeros(x.shape[:-1],np.int32)
    for i,j in combinations(range(x.shape[-1]),2):
        v = (v<<1) + (x[...,i]==x[...,j])
    return v


class Kernel:
    def __init__(self, n, *, histories=None):
        self.n = n
        self.paths = paths(n) if histories is None else tuple(histories)
        blocks = [states(h,n) for h in self.paths]
        self.start = np.cumsum([0]+list(map(len,blocks)),dtype=np.int32)
        copies = np.concatenate(blocks)
        self.parts = list(parts((),n))
        codes = np.full(2**(n*(n-1)//2),-1,np.int32)
        codes[code(np.array(self.parts))] = np.arange(len(self.parts))
        weights = np.zeros((len(copies),len(self.parts)),np.uint8)
        self.bits = np.array(list(product((0,1),repeat=n)))
        for pick in self.bits:
            group = codes[code(copies[:,np.arange(n),pick])]
            require((group>=0).all(),"Unmapped founder partition")
            weights[np.arange(len(copies)),group]+=1
        counts,ix = np.unique(weights,axis=0,return_inverse=True)
        self.index = ix.ravel().astype(np.int32)
        self.weights = counts / float(2**n)
        require(np.all(self.weights.sum(axis=1)==1),"Non-normalized founder weights")
        self.free = self.parts.index(tuple(range(n)))
        calls = np.array(list(product(range(3),repeat=n)))
        self.valid = (calls<2).sum(axis=1)>=2
        self.errors = np.where(calls[:,None,:]==2,1.,np.where(
            calls[:,None,:]==self.bits[None,:,:],1.-ERROR,ERROR)).prod(axis=2)
        self.powers = np.array([3**k for k in reversed(range(n))],np.int32)
        self.patterns = []
        for j,p in enumerate(self.parts):
            count = max(p)+1
            for a in product((0,1),repeat=count):
                k = sum(a[t]<<(n-i-1) for i,t in enumerate(p))
                self.patterns.append((j,k,count,sum(a)))

    def lookup(self,ones,zeros):
        # Integrate one allele per distinct founder. Marginalize unobserved
        # genotypes and error after mixing over the 2^n sampled-copy choices.
        u,v = ones.astype(float)+.5,zeros.astype(float)+.5
        truth = np.zeros((len(u),2**self.n,len(self.parts)))
        moments = {}
        for j,k,n,s in self.patterns:
            if (n,s) not in moments:
                value = np.ones(len(u))
                for i in range(n):
                    value *= (u+i if i<s else v+i-s)/(u+v+i)
                moments[n,s]=value
            truth[:,k,j]=moments[n,s]
        free = self.errors @ truth[:,:,self.free:self.free+1]
        ratios = (self.errors @ (truth @ self.weights.T))/free
        ratios[:,~self.valid] = 1.
        require(np.isfinite(ratios).all() and ratios.min()>0,"Emission ratios")
        return ratios


kernel = lru_cache(None)(Kernel)


def routes(values,start,n):
    result = {}
    for h,v in zip(paths(n),values,strict=True):
        k = h.route(start)
        result[k] = max(result.get(k,-np.inf),v)
    require(set(result)==set(ROUTES),"Unavailable route")
    return result


def simulate(h,data,rng):
    # Generate continuous crossover positions independent of the fitting code.
    n = len(data["cm"])
    size = len(h.arrows) + 1
    if data["calls"].shape != (n, size):
        raise ValueError("Missing-call mask must match the simulated path")
    freq = rng.beta(data["ones"]+.5,data["zeros"]+.5)
    begin = np.r_[0,np.flatnonzero(np.diff(data["chrom"]))+1]
    def inherit(copies):
        out = np.empty(n,bool)
        for a,b in zip(begin,np.r_[begin[1:],n]):
            loc = (data["cm"][a:b]-data["cm"][a])*.01
            events = np.sort(rng.uniform(0,loc[-1],rng.poisson(loc[-1])))
            pick = (rng.integers(2)+np.searchsorted(events,loc))%2
            out[a:b] = copies[np.arange(a,b),pick]
        return out
    inherited = {}
    for x,pp in h.pedigree:
        two = [inherit(inherited[y]) for y in pp]
        two.extend(rng.random(n)<freq for _ in range(2-len(pp)))
        inherited[x] = np.column_stack(two)
    calls = np.column_stack([inherited[x][np.arange(n),rng.integers(2,size=n)] for x in range(size)])
    calls ^= rng.random(calls.shape)<ERROR
    return np.where(data["calls"]==2,2,calls).astype(np.uint8)
