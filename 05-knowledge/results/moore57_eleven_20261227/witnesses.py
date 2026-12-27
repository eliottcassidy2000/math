"""Integer color tables for the eleven exception candidates in jordan.py."""
import json
import numpy as np
from jordan import W, moments, EXCEPTIONS

def check_table(rows,U,a):
    v,M,y=moments((1,1,1,1,1))
    constant=(v==v[:,0,None]).all(axis=1)
    target=a*(11*y-np.asarray(M[constant].sum(axis=0))[0,:])
    possible=W[U][v,np.arange(5)].sum(axis=1)%11==0
    N=M[possible]
    if rows is None:
        from scipy.optimize import milp, LinearConstraint
        r=milp(np.zeros(N.shape[0]),integrality=1,
               constraints=LinearConstraint(N.T,target,target),
               options={'time_limit':120.0})
        if r.x is None:
            raise ValueError((U,r.message))
        rows=np.rint(r.x).astype(int).tolist()
    if not all(type(x) is int and 0<=x<=2970 for x in rows):
        raise AssertionError('invalid multiplicities')
    x=np.array(rows,dtype=np.int64)
    if not np.array_equal(N.T@x,target):
        raise AssertionError('incorrect marginals')
    return rows

if __name__=='__main__':
    import sys
    rebuild='--rebuild' in sys.argv
    data={} if rebuild else json.load(open('tables.json'))
    for i,V in enumerate(EXCEPTIONS):
        U=np.array(V)
        X=W[U]
        if any(len(set(col))!=5 for col in X.T):
            raise AssertionError('not injective')
        norm=(5*(X*X).sum()-(X.sum(axis=0)**2).sum())%11
        if (norm==0)!=(i>=5):
            raise AssertionError('norm boundary')
        a=1 if norm==0 else 11
        key=','.join(map(str,V))
        data[key]=check_table(None if rebuild else data[key],U,a)
        print(key,'variance',norm,'rows',sum(data[key]),flush=True)
        if rebuild:
            with open('tables.json','w') as out:
                json.dump(data,out,indent=None)
                out.write('\n')
