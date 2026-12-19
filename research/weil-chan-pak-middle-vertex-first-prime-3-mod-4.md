# The one-reversed-pair family first returns to primes 3 mod 4 at 619

In the [odd-order middle-vertex construction](https://github.com/eliottcassidy2000/math/blob/75a1138d35213dd31a4f918455e5429e89238dcd/research/weil-chan-pak-one-reversed-mirror-pair.md), the full count is H²+2K(u)². Every odd full count is 1 or 3 mod 8, so this family alone misses the 7 mod 8 prime lane. The first two primes 3 mod 4 in this family with a strong output are **3 and 619**, with a unique marked shore up to isomorphism at 619. That shore has five vertices and outgoing bit rows [18,8,3,5,14], mark 3 (zero-based), H=13 and K=15. Thus an eleven-vertex self-converse tournament has 619 full paths and 13 mirror-fixed paths.

## All-order exclusion below 619

An odd full count needs odd H, and a full count 3 mod 4 needs odd K. If the output is strong, u lies in the initial strong component C of the shore. Write the shore as the ordered sum C + R. A two-path cover contributing to K begins its second path at u and hence restricts to a K(u) cover of C. The vertices of R may split between the two paths in any ordered way, independently of the cover of C. Thus
```
K_Q(u) = K_C(u) * sum_{S ⊆ V(R)} H(R[S]) H(R[V(R)\S]).
```
If R is nonempty, the sum is even by the fixed-point-free subset complement pairing, so the odd-K lane forces Q itself strong. Every Hamilton path of Q contributes to K by splitting immediately before u, so K≥H. By [Busch's strong-tournament lower bound](https://doi.org/10.37236/1141), a shore of order n≥6 has H≥ceil(5^(5/3))=15. Its full count is therefore ≥3·15²=675. This is the same order-cutoff principle as in the [historical H=67 classification](https://github.com/eliottcassidy2000/math/blob/49002cdf6d87b3563b24280eaaaf9d725fc91c4d/session197/lowcycle/PROOF.md), here applied on the marked shore rather than to the full tournament.

The exhaustive replay of shores of orders 1–5 yields exactly the values 3, 27, 75, 123, 187, 243, 323, 459, 531, 619 at most 619 in the 3 mod 4 lane, with primality by trial division. Exactly 120 labelled marked shores realize 619; they form one orbit, as checked by all 5! permutations. This proves the threshold only for the specified construction, not for all self-converse or all strong tournaments.

## Replay (JavaScript)
```js

function graph(n,mask){const a=Array.from({length:n},()=>Array(n).fill(false));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=!!(mask>>k++&1);a[j][i]=!a[i][j]}return a}
function h(a){const n=a.length,N=1<<n,d=new Int32Array(N*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&a[i][j])d[(s|1<<j)*n+j]+=d[s*n+i];return d.slice((N-1)*n).reduce((x,y)=>x+y)}
function P(a){const n=a.length,out=[];function rec(l,m){if(l.length===n){out.push(l);return}for(let i=0;i<n;i++)if(!(m>>i&1))rec([...l,i],m|1<<i)}rec([],0);return out}
function reachable(a,u){const s=new Set([u]);for(const i of s)for(let j=0;j<a.length;j++)if(a[i][j])s.add(j);return s.size}
function double(a,u){const n=a.length;return Array.from({length:2*n+1},(_,i)=>Array.from({length:2*n+1},(_,j)=>i===j?false:i<n&&j<n?a[i][j]:i>n&&j>n?a[j-n-1][i-n-1]:i===u&&j===u+n+1?false:i===u+n+1&&j===u?true:i<j))}
function valid(a,l){return l.every((x,k)=>!k||a[l[k-1]][x])}

function tally(a){ const n=a.length,N=1<<n,S=N-1,D=Array.from({length:N},()=>Array(n).fill(0)),hs=[1];
for(let s=1;s<N;s++){
for(let u=0;u<n;u++)if(s>>u&1){const p=s^(1<<u);D[s][u]=p?D[p].reduce((z,v,j)=>z+(a[u][j]?v:0),0):1}
hs[s]=D[s].reduce((a,b)=>a+b)
}
return [hs[S],Array.from({length:n},(_,u)=>D.reduce((v,d,s)=>v+hs[S^s]*d[u],0))]
}
function prime(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true}
let vals=new Set(),w=[];
for(let n=1;n<=5;n++)for(let mask=0;mask<2**(n*(n-1)/2);mask++){
 const a=graph(n,mask),[H,K]=tally(a);
 K.forEach((k,u)=>{const P=H*H+2*k*k;if((P&3)===3 && reachable(a,u)===n&&P<=619){vals.add(P);if(P===619)w.push({mask,H,k,u,rows:a.map(l=>l.reduce((z,b,j)=>z+(b?1<<j:0),0))})}})
}
const ordered=[...vals].sort((a,b)=>a-b);

if(String(ordered)!=="3,27,75,123,187,243,323,459,531,619"||String(ordered.filter(prime))!=="3,619")throw Error("spectrum");
const a=graph(5,41), seen=new Set();
for(const l of P(a)){
 let mask=0,k=0;
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(a[l[i]][l[j]])mask|=1<<k++;else k++;
 seen.add(mask+":"+l.indexOf(3));
}
if(seen.size!==120||w.length!==120||w.some(x=>!seen.has(x.mask+":"+x.u))||h(double(a,3))!==619)throw Error("witness");

```
