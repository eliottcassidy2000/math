from math import comb
D=57
def survivors(Q):
    for l in range(1,Q+1):
        for m in range(l,Q+1):
            e=Q-m
            R=1
            while comb(R+1,2)<=e:R+=1
            if D>1+m+R+3*e:continue
            star=(m < 2*(D-1-3*e)-6-e and m>3*R)
            if star and m>4*e and 2+R+2*e<D-1:continue
            lo=max(4,D-l+3,1+(D-l)*max(0,D-m)-m)
            hi=1+(4*Q-m)//l
            for s in range(lo,hi+1):
                if Q>comb(s,4):continue
                U=4*Q-m-l*(s-1)
                def B(t):
                    if t>=m:return 0
                    if t<l:return s
                    return m+U+l*(U//(t+1-l))
                forced=sum(j*max(0,s-B(D-j-1)) for j in range(1,D))
                if forced<=comb(s,2)+2*Q:yield (l,m,s)

if __name__=='__main__':
    assert all(not list(survivors(Q)) for Q in range(1,62))
    assert list(survivors(62))==[(1,54,s) for s in range(115,130)]
    print('No nonzero triangle-free degree-57 defect below 62 squares passes the necessary screens.')
