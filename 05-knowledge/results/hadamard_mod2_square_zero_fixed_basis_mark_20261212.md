# Exact labeled roots when the target is alternating and square-zero

Euler's [semisimple and rank-one labeled criteria](https://github.com/eliottcassidy2000/math/commit/90efd63b1bb460d1d8f1b62042fb47ba019cece9) and the [all-order similarity theorem](https://github.com/eliottcassidy2000/math/commit/5ddc34ddb7bf4ebaafc3fb51f2f2482114e032c6) leave a distinction between a canonical Jordan type and an actual target matrix. Here is a complete fixed-basis criterion for symmetric zero-diagonal G over F2 satisfying G^2=0. We decide if there is a symmetric zero-diagonal A with A^2=G in the same basis.

Let c be the all-ones vector, the characteristic vector of the ambient dot product: B(x,x)=B(c,x). Since G is symmetric and square-zero, Gc=0 (read diag G^2). Any admissible A has Ac=0 because diag A^2=0.

* In odd dimension put W=c^perp and T=G restricted to W. Set v=0.
* In even dimension choose a coordinate unit e (so B(c,e)=B(e,e)=1), put W=span(c,e)^perp, let T be the W projection of G restricted to W, and v=G e (which lies in W).

In both cases W is symplectic. Write r=rank(T) and k=dim(W)-2r. Then the criterion is
```
k >= r mod 4,  and  [v in im(T) or r mod 4 = 2 or k >= 4].
```
Here r is even and the residue is 0 or 2. Every test is ordinary finite-field linear algebra. In even dimension this is a genuinely marked test, not a test of the Jordan blocks of G alone.

For example the two six-label targets C4 plus two isolates and K_(2,4) have the same Jordan type (two size-two blocks and two singletons), and both are alternating and square-zero over F2. The first has no labeled root: choose e at a nonisolated vertex, giving r=2, k=0 in the quotient. The second has a root, for example take the four-cycle 0-1-2-3-0 together with all four edges from {0,1} to {4,5}; its square is the bipartite graph with parts {0,1,2,3} and {4,5}.

## Why the mark is exactly the missing condition

In odd dimension A splits off the norm-one line c with eigenvalue zero. On W it is a self-adjoint S for which B(w,Sw)=0. Hence we just need S^2=T.

In even dimension every possible A has the form
```
A c = 0,
A e = u,
A w = S w + B(u,w)c   (w in W).
```
The parameter u lies in W, and S is self-adjoint with B(w,Sw)=0. Indeed the c part of A e would be B(e,Ae), which vanishes, and the other contact is forced by self-adjointness. Squaring these formulas gives T=S^2 and v=Su. Thus u can be supplied exactly when v belongs to im(S). Also G^2=0 implies T^2=0 and v lies in ker(T). This derivation gives an actual lift once S and a preimage of v have been chosen.

## Nilpotent symplectic proof

On W every form B(-, S^j -) is alternating. For odd j it is a congruence of B(-,S-); for even j it is a congruence of B itself. All power ranks are therefore even and every S Jordan multiplicity m_j is even. Conversely any nilpotent list with that property is realized on a symplectic space by pairing equal chains using off-diagonal reversal forms. Since T^2=0 and S^2=T, lengths above four are excluded. The two equations are
```
r = m_3 + 2 m_4,
k = m_1 + 2 m_2 + m_3.
```
With every m_j even, they are feasible exactly when k>=r mod 4. All square-zero T of this rank with B(-,T-) alternating are symplectically conjugate. To see it, I=im(T) is isotropic and ker(T)=I^perp. Choose an isotropic dual J and a symplectic complement K, then put the nondegenerate alternating form B(-,T-) on J in symplectic normal form. This yields a normal form for T determined by r alone, so a model S can be conjugated to square to the prescribed T.

If v lies in I it is automatically in im(S). Otherwise we need a square root with some vector in (ker T intersect im S) outside I. This happens exactly when m_2 or m_3 is positive, by looking at which members of each chain lie in ker S^2 and which are images of S or S^2. The system above allows this iff either r=2 mod 4 or k>=4 (subject to feasibility). It suffices to produce one such vector: the symplectic stabilizer of T is transitive on ker(T) minus I. On the splitting ker(T)=I+K, the group on K is symplectic and transitive on nonzero vectors. An I component can then be added by two transvections at x and x+i, where x is in K pairing to one with the current K component and i is any chosen element of I. They both commute with T and together add i. This finishes the fixed-basis criterion.

## Exhaustive check

The replay compares the theorem against squares of *every* labeled simple adjacency through order six. The square-zero alternating targets number 1,1,1,4,16,76, of which 1,1,1,1,1,16 respectively have a labeled alternating root.

```js
function product(A,B){return A.map(a=>{let z=0;for(let i=0;i<B.length;i++)if(a>>i&1)z^=B[i];return z;});}
function rank(A,n){A=A.slice();let r=0;for(let j=0;j<n;j++){let i=r;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];for(let k=r+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[r];r++;}return r;}
function test(G){
 const n=G.length,N=(1<<n)-1;
 let r,k,outside=false;
 if(n%2){r=rank(G,n);k=n-1-2*r;}
 else{
  const T=G.slice(1,-1).map(x=>{let y=x^G[n-1];return y&1?y^N:y;});
  r=rank(T,n);k=n-2-2*r;outside=rank([...T,G[0]],n)>r;
 }
 return {r,k,outside,ok:k>=r%4&&(!outside||r%4===2||k>=4)};
}
for(let n=1;n<=6;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const candidates=[],roots=new Set();let count=0,allowed=0;const rejected=[];
 for(let m=0;m<1<<pairs.length;m++){
  const X=Array(n).fill(0);pairs.forEach(([i,j],k)=>{if(m>>k&1){X[i]|=1<<j;X[j]|=1<<i;}});
  const G=product(X,X);
  if(G.every((x,i)=>!(x>>i&1))&&product(G,G).every(x=>!x))roots.add(G.join());
  if(G.every(x=>!x))candidates.push(X);
 }
 for(const X of candidates){
  const p=test(X), v=roots.has(X.join());count++;if(v)allowed++;
  if(v!==p.ok)throw Error(JSON.stringify({n,X,p,v}));
  if(!v&&rejected.length<2)rejected.push([X,p]);
 }
 console.log({n,count,allowed,rejected});
}
```
