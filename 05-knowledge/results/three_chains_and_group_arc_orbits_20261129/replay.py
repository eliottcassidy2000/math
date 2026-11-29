from itertools import combinations

def add(a,mask):
   n=len(a)
   return tuple(z+((not (mask>>i&1))<<n) for i,z in enumerate(a))+(mask,)

def h(a):
   n=len(a); out=[0]*(n<<n); mask=(1<<n)-1
   for i in range(n):out[(1<<i)*n+i]=1
   for s in range(1,1<<n):
      for i in range(n):
         k=out[s*n+i]
         if k:
            r=a[i]&~s
            while r:
               j=r&-r;out[(s|j)*n+j.bit_length()-1]+=k;r-=j
   return sum(out[mask*n:])

def delv(a,v):
   return tuple((s&((1<<v)-1))|((s>>(v+1))<<v) for i,s in enumerate(a) if i!=v)

def flip(a,i,j):
   b=list(a);b[i]^=1<<j;b[j]^=1<<i;return tuple(b)


def transitive(n):
   return tuple(((1<<n)-1)^((1<<(i+1))-1) for i in range(n))

def fan(k):
   a=transitive(k+2)
   for j in (k//2,k+1-k//2,k+1):a=flip(a,0,j)
   return a

def auto(a):
   from itertools import permutations
   n=len(a)
   return sum(all((a[i]>>j&1)==(a[p[i]]>>p[j]&1)
                  for i,j in combinations(range(n),2))
              for p in permutations(range(n)))

def cyclic(n):
   return tuple(sum(1<<((i+j)%n) for j in range(1,(n+1)//2)) for i in range(n))

def p2(n,p):
   v=0
   while n%p==0:
      n//=p
      v+=1
   return v

def apex_count(word):
   return 1+sum((1<<(j-i-1))+(j==i+1)
                for i,x in enumerate(word) if x
                for j in range(i+1,len(word)) if not word[j])

def main():
   a=(14,60,56,48,33,1)
   b=flip(a,3,5)
   assert (h(a),h(b))==(23,25)
   assert (h(delv(a,1)),h(delv(b,1)))==(11,13)
   a=fan(6)
   assert h(a)==63 and auto(a)==1
   adj=[(i,j,h(flip(a,i,j))) for i,j in combinations(range(8),2)]
   assert [(i,j,z) for i,j,z in adj if abs(z-63)==2]==[(0,4,61)]
   b=flip(a,0,4)
   heights=set()
   for x,y in combinations(set(range(8))-{0,4},2):
      heights.add(tuple(sorted((h(delv(delv(a,y),x)),h(delv(delv(b,y),x))))))
   assert (23,25) not in heights
   for p in range(3,100,2):
      t=1<<(p-1)
      e=t*(2*t-1)
      assert e-1==(t-1)*(2*t+1)
      assert 8*(e+1)==(4*t-1)**2+7
      assert p2(e-1,3)==2+p2((p-1)//2,3)+p2(p,3)
      assert p2(e+1,7)==(p%3==2)
      if p>=5:
         k=p-1
         assert apex_count([j not in {k//2,k+1-k//2,k+1}
                            for j in range(1,k+2)])==t-1
      assert apex_count([1]+[0]*p) == (1<<p)+1
   e=(1<<60)*((1<<61)-1)
   assert p2(e-1,3)==3 and p2(e-1,7)==1
   f1,f2=2432582681,1092853292237112554142488617
   assert e+1==f1*f2 and f1%7 in [1,2,4] and f2%7 in [1,2,4]
   tri=cyclic(3)
   a=tuple((tri[i]|56) if i<3 else tri[i-3]*8 for i in range(6))
   assert h(a)==9 and auto(a)==9
   assert h(flip(a,0,3))==17
   for (i,j),v in zip([(1,0),(0,1),(1,1),(1,2)],[27,27,45,45]):
      b=a
      for k in range(3):b=flip(b,k*i%3,3+k*j%3)
      assert h(b)==v and auto(b)==3
   a=cyclic(9)
   assert h(a)==3267 and auto(a)==9
   for i in (0,3,6):a=flip(a,i,i+1)
   assert h(a)==2697 and auto(a)==3
   print("nested small flip, 63 boundary, perfect factors and group cosets checked")

if __name__=='__main__':main()
