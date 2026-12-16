# The two-hole veto law is a gain-graph coloring count

The [random-head sparse veto law](https://github.com/eliottcassidy2000/math/blob/3bbaea3d3dc129bc065085fa23976095f7f278fd/research/gilbreath-random-fringe-sharp-sparse-veto-law.md) gives the leading term. Exactly two unpinned holes allow a finite-field formula instead. This concerns uniformly random nonzero deficits at fixed named slots, not actual primes or the fixed-head doubling census.

Let r,s be the two holes and V the positions with nonzero deficits. An ordered pair of distinct positions i,j gives a veto iff i≠r, j≠s and
`a_j = [(s−j)/(r−i)] a_i`.
Consequently the number of heads **without** any unit-slope veto is the zero-free chromatic count of the directed gain multigraph on V, with this edge for every valid ordered pair. This is the [Zaslavsky gain-graph rule](https://people.math.binghamton.edu/zaslav/Tpapers/tfs.pdf) in a prime-field multiplicative group: each edge forbids a relationship, not a color. Parallel edges are separate constraints unless their gains coincide after orienting them alike. The no-veto probability is the count divided by (p−1)^|V|.

For example, take six nonzero positions 0,…,5 and holes 4,5. For every prime **p≥31**, the exact no-veto count, at q=p−1, is
```
q^6 − 21q^5 + 204q^4 − 1114q^3 + 3368q² − 4476q.
```
Among primes p>5 the exact exceptions are **7, 11, 13, 17, 19, 29**. The leading veto coefficient 21 agrees with the earlier injection count, but the exceptional small fields and the second coefficient are invisible to that count.

| p | Coefficients from q through q^6 |
|---:|:---|
| 7 | −3052, 2572, −930, 183, −20, 1 |
| 11 | −4116, 3200, −1084, 202, −21, 1 |
| 13, 17 | −4444, 3362, −1114, 204, −21, 1 |
| 19 | −4472, 3368, −1114, 204, −21, 1 |
| 29 | −4470, 3368, −1114, 204, −21, 1 |

A zero pinned at 5 with holes 3,4, for example, reduces to a different polynomial, q^5−13q^4+75q^3−218q²+264q, valid for p>5 except p=7. Zeros at 3 or 4 in the three-hole suffix 3,4,5 each give the same generic polynomial with final coefficient 266 instead, and exceptions 7 and 13.

## Replay and why it suffices for all primes

Inclusion–exclusion over edge subsets counts zero for an inconsistent system of gain equations and q^c for a consistent one with c components. A spanning forest transports one free nonzero value per component. When an added edge stays inside a component, its rational gain either matches the resulting path ratio or gives a nonzero cross determinant. A rational match also matches mod p for p>5; taking or omitting that edge cancels the branch. The only possible first departure from the rational recursion is a formerly nonzero determinant becoming zero. The factor ledger therefore contains every exceptional prime, without needing to sample large fields. A balanced cycle in this proof plays exactly the same bookkeeping role as the common phase in [the marked path/jet chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md): the intermediate transport can be erased only if the return condition is retained. This analogy gives no arithmetic comparison map by itself.

The code also checks several small-field cases by an independent projective color enumeration (fix one nonzero deficit to 1 and restore its q scalings).
```js
function poly(V,r,s,p=0) {
 const edges=[];
 for(let i=0;i<V.length;i++)for(let j=0;j<V.length;j++)if(i!==j&&V[i]!==r&&V[j]!==s)
   edges.push([i,j,s-V[j],r-V[i]]);
 const n=V.length, par=V.map((_,i)=>i),N=V.map(()=>1),D=V.map(()=>1),C=Array(n+1).fill(0), exc=new Set();
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 const norm=(a,b)=>{if(p)return [(a%p+p)%p,(b%p+p)%p];const g=gcd(a,b);return [a/g,b/g];};
 const divides=x=>p?x%p===0:x===0;
 const find=i=>{let a=1,b=1;while(par[i]!==i){[a,b]=norm(a*N[i],b*D[i]);i=par[i];}return [i,a,b];};
 function go(k,c,sign){
   if(k===edges.length){C[c]+=sign;return;}
   const [i,j,a,b]=edges[k], [I,u,v]=find(i),[J,x,y]=find(j);
   const l=a*u*y, m=b*v*x;
   if(I===J&&divides(l-m))return; // include and omit cancel exactly
   go(k+1,c,sign);
   if(I===J){if(!p)exc.add(Math.abs(l-m));return;}
   par[J]=I;[N[J],D[J]]=norm(l,m);
   go(k+1,c-1,-sign);
   par[J]=J;N[J]=D[J]=1;
 }
 go(0,n,1);
 return [C,[...exc]];
}
function factors(E){
 const R=new Set();
 for(let e of E){for(let k=2;k*k<=e;k++)if(e%k===0){R.add(k);while(e%k===0)e/=k;}if(e>1)R.add(e);}
 return [...R].sort((a,b)=>a-b);
}
function brute(V,r,s,p){
 const H=[1];let n=0;const mod=x=>(x%p+p)%p;
 function go(){
   if(H.length===V.length){++n;return;}
   const j=H.length;
   for(let x=1;x<p;x++){
     if(H.some((y,i)=>(V[i]!==r&&V[j]!==s&&mod((r-V[i])*x-(s-V[j])*y)===0)
           ||(V[i]!==s&&V[j]!==r&&mod((s-V[i])*x-(r-V[j])*y)===0)))continue;
     H.push(x);go();H.pop();
   }
 }
 go();return BigInt(n*(p-1));
}
const evalp=(C,t)=>C.reduceRight((x,y)=>x*BigInt(t)+BigInt(y),0n);
const V=[0,1,2,3,4,5];const [C,E]=poly(V,4,5);
if(C.join()!=="0,-4476,3368,-1114,204,-21,1"||factors(E).filter(p=>p>5).join()!=="7,11,13,17,19,29")throw Error("generic");
for(const p of [7,11,13])if(brute(V,4,5,p)!==evalp(poly(V,4,5,p)[0],p-1))throw Error("brute "+p);
for(const [W,r,s] of [[[0,1,2,3,4],3,4],[[0,1,2,4,5],4,5],[[0,1,2,3,5],3,5]]){
 for(const p of [7,11,13])if(brute(W,r,s,p)!==evalp(poly(W,r,s,p)[0],p-1))throw Error("brute with zero "+p);
}
```
