# No directed cycle through five million in the irreducible Tribonacci prime-clock graph

Follow the [reciprocal Vieta-chain result](https://github.com/eliottcassidy2000/math/blob/baf20a697aa2db92a30a902b49213130569844c3/research/gauss-chan-pak-reciprocal-prime-clock-vieta-chain.md) beyond reciprocal pairs. The vertices are primes p≡1 mod 3 for which G=X³−X²−X−1 is irreducible. Draw a ceiling arrow p→q if p divides L_q=(q²+q+1)/3, and keep it as an actual arrow only if p divides the clock order of θ modulo q. An arrow can carry a lifted p-digit into the q clock's base address.

**Finite result.** The induced ceiling graph through 5,000,000 has 58,035 vertices and 31,929 arrows; the actual graph has 31,677 arrows. A topological deletion exhausts both graphs. The longest directed path in either graph has eight edges; an actual witness is
```
331 → 31 → 67 → 37 → 4783 → 3037 → 37189 → 38767 → 664789.
```
It goes both up and down, so prime size is not itself a descent rank. This is finite and does not establish a global order, a statement about automorphism towers, or Collatz termination.

The irreducible restriction matters even for triangles. For example, dropping it in the ceiling graph gives the directed triangle **331→31→5233→331**: the relevant ceiling ratios are 1, 294511 and 7, respectively. The cubic G has a root 3796 modulo 5233.

**Certificate.** Sieve primes, then use the cubic discriminant −44. At the odd primes having square discriminant (p a quadratic residue mod 11), the cubic is either split or irreducible; it is split precisely if θ^p=θ in the quotient ring. Its only possible ramified prime in this vertex domain would have to divide 44, so none do. For each vertex p, the only candidate q are in the two known residue classes of nontrivial cube roots of unity mod p. For a ceiling arrow let L_q=p^e u. The established bound ord(θ)|L_q shows that p divides the actual order iff θ^u≠1. This tests each arrow by exponentiation without finding the full order. Deleting zero-indegree vertices is a cycle certificate; in the same pass the longest-path recurrence is the maximum of predecessor lengths plus one.

```js
const B=5000000;let prime=new Uint8Array(B+1);prime.fill(1,2);for(let d=2;d*d<=B;d++)if(prime[d])for(let j=d*d;j<=B;j+=d)prime[j]=0;
function mul(a,b,p){let c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]=(c[i+j]+a[i]*b[j])%p;for(let i=4;i>=3;i--)for(let j=1;j<=3;j++)c[i-j]=(c[i-j]+c[i])%p;return c.slice(0,3)}
function pow(n,p){let a=[0,1,0],r=[1,0,0];for(;n;n=Math.floor(n/2)){if(n%2)r=mul(r,a,p);a=mul(a,a,p)}return r;}
function spow(a,n,p){let r=1;for(;n;n=Math.floor(n/2)){if(n%2)r=r*a%p;a=a*a%p;}return r;}
let A=[]; const marked=new Uint8Array(B+1);for(let p=7;p<=B;p+=6)if(prime[p]&&[1,3,4,5,9].includes(p%11)&&pow(p,p).join()!=="0,1,0"){A.push(p);marked[p]=1;}
const E=new Map(),F=new Map();let NE=0,NF=0;
for(const p of A){let r=1;for(let a=2;r===1;a++)r=spow(a,(p-1)/3,p);const U=[],V=[];
 for (let c of [r,r*r%p])for(let q=c;q<=B;q+=p)if(marked[q]){
   U.push(q);NE++;let m=(q*q+q+1)/3;while(m%p===0)m/=p;if(pow(m,q).join()!=="1,0,0"){V.push(q);NF++;}
 }E.set(p,U);F.set(p,V);}
function components(H,edges){let ind=new Map(A.map(a=>[a,0]));for(const [,N] of H)for(const q of N)ind.set(q,ind.get(q)+1);
let Q=A.filter(a=>ind.get(a)===0),long=new Map(A.map(a=>[a,[a]]));for(let i=0;i<Q.length;i++)for(const q of H.get(Q[i])){const a=Q[i];if(long.get(a).length+1>long.get(q).length)long.set(q,[...long.get(a),q]);let v=ind.get(q)-1;ind.set(q,v);if(!v)Q.push(q);}
const S=A.filter(a=>ind.get(a)>0),Sset=new Set(S);let best=null;for(const a of S){let seen=new Set([a]),paths=[[a]];for(let i=0;i<paths.length;i++){const P=paths[i]; if(best&&P.length>=best.length)continue;for(const b of H.get(P.at(-1)))if(b===a){best=P;break}else if(Sset.has(b)&&!seen.has(b)){seen.add(b);paths.push([...P,b]);}}}
return {edges,removed:Q.length,residual:S.length,best,longest:[...long.values()].sort((a,b)=>b.length-a.length)[0]};}
const c=components(E,NE), a=components(F,NF);
if(A.length!==58035 || NE!==31929 || NF!==31677 || c.removed!==A.length || a.removed!==A.length || a.longest.length!==9)throw Error(JSON.stringify({c,a}));
```
