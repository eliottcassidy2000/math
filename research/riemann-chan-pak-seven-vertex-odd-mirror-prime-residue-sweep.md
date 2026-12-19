# The seven-vertex odd mirror has five prime counts in the 7 mod 8 lane

An exhaustive sweep of odd self-converse tournaments with a named reversing involution on at most seven vertices gives these **full** Hamiltonian-path counts that are prime and 7 modulo 8:

    3 or 5 vertices       none
    7, transitive owner   31, 71, 79, 151
    7, cyclic owner       31, 127

Here owner refers to the [tournament on reflected pairs](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md), not to the full board. The strong 31 example has out-neighbor bitmasks [42,104,107,32,47,64,25] on labels 0,...,6, with 6 fixed and (0,1),(2,3),(4,5) reflected. Its forward and reverse reachable sets from 0 are both all seven vertices. The 31 count also occurs in [the asymmetric gluing construction](https://github.com/eliottcassidy2000/math/blob/3e37afd7104f2c48052e97b1bc971afae4e8dd0b/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md); the sweep here additionally isolates the other prime values and separates the two owner types.

## Exact enumeration

Name each pair's seam winner 0, so no seam masks are needed. Reordering the pairs reduces their owner tournament to one transitive type for m<=2 and the transitive and cyclic types for m=3. Each owner edge chooses independently which bit gives it the preferred direction, and the fixed center independently chooses the bit it beats on each pair. This exhausts the boards. The two seven-vertex owner types thus have 64 signings each (not necessarily distinct unlabeled boards). Count ordinary paths by subset DP on all 2m+1 vertices, not by the folded read.

```js
function h(A){
 const n=A.length,D=new Uint32Array((1<<n)*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<(1<<n);s++)for(let i=0;i<n;i++)if(D[s*n+i])
  for(let j=0;j<n;j++)if(!(s>>j&1)&&(A[i]>>j&1))D[(s|1<<j)*n+j]+=D[s*n+i];
 return D.slice(((1<<n)-1)*n).reduce((a,b)=>a+b,0);
}
const primes=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
for(let m=1;m<=3;m++)for(let U of m===3?[0,2]:[0]){
 const E=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)E.push([i,j]);
 const out=new Set();
 for(let B=0;B<(1<<E.length);B++)for(let C=0;C<(1<<m);C++){
  const c=2*m,A=Array(c+1).fill(0);
  const set=(i,j,z)=>{if(z)A[i]|=1<<j;else A[j]|=1<<i;};
  for(let i=0;i<m;i++){set(2*i,2*i+1,true);set(c,2*i,C>>i&1);set(c,2*i+1,!(C>>i&1));}
  E.forEach(([i,j],k)=>{const p=U>>k&1?i:j,q=i+j-p;
   for(let x=0;x<2;x++)for(let y=0;y<2;y++)set(2*p+x,2*q+y,x===(B>>k&1));});
  const H=h(A); if(H%8===7&&primes(H))out.add(H);
 }
 const got=[...out].sort((a,b)=>a-b).join(',');
 if(got!==(m<3?'':U===0?'31,71,79,151':'31,127'))throw Error(got);
}
```
The enumeration is restricted to these sizes and does not assert that the next admissible prime values have odd self-converse realizations.
