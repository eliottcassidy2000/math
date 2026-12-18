# Two switch erasures at degree six: exactly 398 marks

This extends the [142-mark sixth-moment library](https://github.com/eliottcassidy2000/math/blob/2cf3c73f7099eb85245e7375d1e889fd118c723d/research/riemann-prouhet-sharp-sixth-moment-142-mark-library.md) and the [sharp 270-mark one-erasure construction](https://github.com/eliottcassidy2000/math/blob/0a2f988a9d14c30efa32aab4d2d8cd00d9d78c46/research/prouhet-sharp-sixth-moment-switches-with-prime-field-resultants.md). The loss is of whole switches; each remaining template preserves all positional moments through degree six and the full surviving bank must have divided radix-jump gcd 1 for each integer radix b>=2.

**Lower bound.** In degree d>=1 with e erasures, at least e+1 switches must have nonzero P(-1); otherwise delete them, and radix two retains the unwanted common prime 3. Every such switch needs at least 2^(d+1) marks by the signed odd-count divisibility. There must be at least e+2 switches in all: if only one survives, its divided polynomial cannot evaluate to a unit at every radix (it would be constant +-1, and then the switch has disallowed binomial coefficients). Newton identities force at least 2(d+1) marks in a further orientation. Thus the general lower bound is (e+1)2^(d+1)+2(d+1), which for d=6, e=2 is 398.

**Construction.** Take the Gloden 14-mark ideal switch read from [Borwein–Lisoněk–Percival, section 1.2](https://www.cecm.sfu.ca/~pborwein/PAPERS/P163.pdf) and the three product switches with step lists
```
1, 41, 89, 103, 107, 109, 139
1, 23, 43, 47, 131, 137, 211
1, 31, 53, 59, 79, 179, 193
```
The 128 subset sums in each row are distinct. Its normalized polynomial is the product of its six prime-order geometric sums. The nontrivial orders are disjoint across rows, so no evaluation modulo any prime gives a common zero of two different large switches: away from the radix 1 this would give two different multiplicative orders, while at 1 the characteristic would have to equal both prime orders. For each large-small pair the following exact norms exclude prime-field roots, by the same criterion as in the preceding results. The first column is the prime order s; the last column lists distinct prime factors of the norm. None is s or 1 modulo s.

|s|Norm|Prime factors|
|---:|---:|:---|
|23|1|none|
|31|3721|61|
|41|167281|409|
|43|1|none|
|47|316969|563|
|53|279841|23|
|59|124609|353|
|79|17530554409|132403|
|89|326287828506721|18063439|
|103|55576026034489|7454933|
|107|27654066603224161|166295119|
|109|34413611713101721|185509061|
|131|9462597413429689|97275883|
|137|21171134940247681|145503041|
|139|504791625180359480209|22467568297|
|179|40232607027403860001321|200580674611|
|193|357168648783899839709597329|33581, 562785683|
|211|46969053550489310956387681|3797, 1804950547|

Thus every pair works, exactly the condition for tolerating two whole-template deletions among four. The shared window is 596 slots; **not claimed optimal**. The layouts keep all three parity switches anchored at slot zero, so at least one surviving switch has constant coefficient ±1 even after two losses. For a disjoint writable layout, translate the templates and **strip the known radix powers** before taking the gcd. Without stripping these powers, raw disjoint recovery is impossible after any erasure by [the anchor-congestion argument](https://github.com/eliottcassidy2000/math/commit/f8e724e81c736e66fdaa0f478de5d1efddb76ab1). This proves the sharp mark bound independently of window optimization. It is not a bound on prime-weighted cancellation.

## Replay (JavaScript / BigInt)

```js
const A=[0,18,27,58,64,89,101],B=[1,13,38,44,75,84,102];
const P=Array(103).fill(0n);for(const i of A)P[i]=1n;for(const i of B)P[i]=-1n;const Q=P.slice();for(let k=0;k<7;k++){let t=0n;for(let i=Q.length-1;i>=0;i--){let u=Q[i];Q[i]=t;t+=u;}if(t)throw Error();Q.pop();}
const abs=n=>n<0n?-n:n;
function det(M){let d=1n,s=1n;for(let i=0;i<M.length-1;i++){if(!M[i][i]){let j=M.findIndex((r,j)=>j>i&&r[i]);if(j<0)return 0n;[M[i],M[j]]=[M[j],M[i]];s=-s;}const p=M[i][i];for(let j=i+1;j<M.length;j++)for(let k=i+1;k<M.length;k++)M[j][k]=(M[j][k]*p-M[j][i]*M[i][k])/d;for(let j=i+1;j<M.length;j++)M[j][i]=0n;d=p;}return abs(s*M.at(-1).at(-1));}
function norm(q){const c=Array(q).fill(0n);for(let i=0;i<Q.length;i++)c[i%q]+=Q[i];const M=Array.from({length:q-1},(_,i)=>Array.from({length:q-1},(_,j)=>c[(i-j+q)%q]-c[(q-1-j+q)%q]));return det(M);}
function prime(q){for(let p=2;p*p<=q;p++)if(q%p===0)return false;return q>=2;}

function norm2(q){const d=Q.length-1;const c=Array(d).fill(0n);let u=Array(d).fill(0n);u[0]=1n;const step=w=>{const t=w[d-1]/Q[d];const v=[0n,...w.slice(0,-1)];for(let i=0;i<d;i++)v[i]-=t*Q[i];return v;};for(let j=0;j<q;j++){for(let i=0;i<d;i++)c[i]+=u[i];u=step(u);}u=c;const M=Array.from({length:d},()=>Array(d));for(let j=0;j<d;j++){for(let i=0;i<d;i++)M[i][j]=u[i];u=step(u);}return det(M);}
const lists=[[1,41,89,103,107,109,139],[1,23,43,47,131,137,211],[1,31,53,59,79,179,193]];
const data=[[23,"1",[]],[31,"3721",[61]],[41,"167281",[409]],[43,"1",[]],[47,"316969",[563]],[53,"279841",[23]],[59,"124609",[353]],[79,"17530554409",[132403]],[89,"326287828506721",[18063439]],[103,"55576026034489",[7454933]],[107,"27654066603224161",[166295119]],[109,"34413611713101721",[185509061]],[131,"9462597413429689",[97275883]],[137,"21171134940247681",[145503041]],[139,"504791625180359480209",[22467568297]],[179,"40232607027403860001321",[200580674611]],[193,"357168648783899839709597329",[33581,562785683]],[211,"46969053550489310956387681",[3797,1804950547]]];
const seen=new Set();
for(const L of lists){
 let sub=[0];
 for(const s of L){if(s!==1){if(seen.has(s))throw Error("repeated order");seen.add(s)}
 sub=sub.concat(sub.map(x=>x+s));}
 if(new Set(sub).size!==128)throw Error("subset-sum collision");
}
for(const [s,N,F] of data){
 if(!prime(s)||!seen.delete(s))throw Error("order");
 let n=norm2(s);
 if(n!==BigInt(N))throw Error("norm");
 for(const p of F){
  if(!prime(p)||p===s||(p-1)%s===0||n%BigInt(p))throw Error("factor");
  while(n%BigInt(p)===0n)n/=BigInt(p);
 }
 if(n!==1n)throw Error("unfactored norm");
}
if(seen.size)throw Error("missing certificate");
```
