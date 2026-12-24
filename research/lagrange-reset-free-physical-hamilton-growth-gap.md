# Reset-free physical words have strictly faster Hamilton growth

The [exact unrestricted floor](https://github.com/eliottcassidy2000/each-problem/commit/951bf25f5ec9ec6ee7390a782af8ffe88a6823f3) has base 5^(1/3)=1.70997… per letter. For the same O/Z/J grammar, call a word reset-free if its transfer matrix has rank at least two over Q. Equivalently it has no rank-at-most-one contiguous factor, since any such factor would collapse the whole product, and the whole word itself is a factor. For each L let h_L^free minimize H of reset-free words of length L ending Z or J. Then

    1.7614 < liminf_(L→∞) (h_L^free)^(1/L)
              ≤ limsup_(L→∞) (h_L^free)^(1/L)
              ≤ ((9+sqrt(113))/2)^(1/4) = 1.7700004732…

This gives a strict separation even without assuming a limit. The endpoints are not asserted to match.

## Certified lower bound

Use the nonnegative physical coordinates from S249. For the terminal Z/J the read is F=(2,1,3,1) on the preceding state, and the seed is e_3. Set G=(2,0,3,1)≤F. Each one-letter right multiplication sends G to a componentwise greater or equal row. Exact matrix enumeration gives 26 minimal rank-one factors of length at most 8. Every truly reset-free word avoids those factors; the converse is not needed.

In the reversed word order for row multiplication, build the finite prefix automaton avoiding the reversals of the 26 factors. At each prefix state keep only componentwise-minimal rows, starting with G at the empty state. A deleted row can be simulated by a dominated row with the same available suffixes; future matrices are nonnegative. The exact 35-state calculation at length 127 yields

    min_(all surviving rows y) min_(i:G_i>0) y_i/G_i
      = 100517939609069636977592917142985 / 6 = c.

Equivalently each length-127 reset-free block sends G to at least cG. The rigorous inequality c>(17614/10000)^127 is an integer power comparison in the replay. Split the first L−1 letters into complete blocks plus a remainder, ignoring additional cross-block reset constraints. By monotonicity the resulting normalized scalar is at least 3c^floor((L−1)/127), proving the lower root bound. No empirical growth extrapolation is used.

## Upper witness with no reset at any length

The chronological block OOJJ has matrix

    [[4,4,8,4],
     [4,4,8,4],
     [1,1,1,0],
     [0,0,0,0]].

It has two nonzero eigenvalues, roots of x²−9x−8, so every positive power has rank at least two. Every word that is a suffix of (OOJJ)^k is therefore reset-free as well: a rank drop there would lower the rank of the complete power. For each length choose a suffix ending in J. There are only four possible partial initial blocks, and subsequent full powers have norm O(((9+sqrt(113))/2)^k). This gives the upper bound for all lengths. Thus restriction to words with at most one visible reset trigger is not needed; the upper witness uses infinitely many triggers while never attaining rank one.

The reset-free words may have other sources of compositeness. This is a height statement in the three-letter physical grammar, not an all-target or prime-value claim.

```js
(() => {
const bases=[[1,0,0,0],[0,0,0,0],[0,1,1,0],[1,0,2,2]], mats=[bases,[[2,0,2,1],[0,1,1,0],[0,0,0,0],[0,0,0,1]],[[1,0,2,1],[1,0,1,0],[0,1,0,0],[0,0,0,0]]];
const mult=(M,t)=>mats[t].map(r=>[0,1,2,3].map(j=>r.reduce((s,c,i)=>s+c*M[i][j],0)));
const I=bases.map((r,i)=>r.map((_,j)=>+(i===j)));
function rank1(B){const r=B.find(x=>x.some(Boolean));if(!r)return true;const p=r.findIndex(Boolean);return B.every(v=>v.every((x,j)=>r[p]*x===v[p]*r[j]));}
const ps=[];
function go(M,w){
 if(w.length===8)return;
 for(let t=0;t<3;t++){
 const P=mult(M,t),s=w+"OZJ"[t];
 if(rank1(P)){let Q=I;for(const c of s.slice(1))Q=mult(Q,"OZJ".indexOf(c));if(!rank1(Q))ps.push(s);}
 else go(P,s);
 }
}
go(I,"");
const patterns=ps.map(w=>[...w].reverse().join(""));
const pref=[...new Set(["",...patterns.flatMap(w=>Array.from({length:w.length-1},(_,i)=>w.slice(0,i+1)))])];
const edges=pref.map(s=>[..."OZJ"].map(c=>{const t=s+c;if(patterns.some(p=>t.endsWith(p)))return -1;return pref.indexOf(pref.filter(p=>t.endsWith(p)).sort((a,b)=>b.length-a.length)[0]);}));
const mm=([a,b,c,d])=>[[a+d,c,c+2n*d,2n*d],[2n*a,b,2n*a+b,a+d],[a+b,c,2n*a+b,a]];
const less=(a,b)=>a.every((x,i)=>x<=b[i]);const F=[2n,0n,3n,1n];
let R=Array.from({length:pref.length},()=>[]);R[0]=[F];
const out=[];
for(let n=1;n<=128;n++){
 const T=Array.from({length:pref.length},()=>[]);
 for(let s=0;s<R.length;s++)for(let i=0;i<3;i++){
 const v=edges[s][i];if(v<0)continue;
 const Q=T[v];
 for(const q of R[s]){const r=mm(q)[i];if(!Q.some(z=>less(z,r))){
 for(let j=Q.length-1;j>=0;j--)if(less(r,Q[j]))Q.splice(j,1);Q.push(r);}}
 }
 R=T;
 if(n%16===0||n>=125){let z=null;for(const arr of R)for(const q of arr)for(const i of [0,2,3]){const a=q[i]*(6n/F[i]);if(z===null||a<z)z=a;}
 out.push([n,z.toString(),Number(z/6n)**(1/n),R.reduce((a,b)=>a+b.length,0)]);}
}
const row=out.find(x=>x[0]===127),z=BigInt(row[1]); if(z*10000n**127n<=6n*17614n**127n)throw Error("growth"); return {row,forbidden:ps.length,states:pref.length};
})()
```
