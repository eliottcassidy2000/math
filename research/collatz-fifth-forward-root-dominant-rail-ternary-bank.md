# Collatz: fifth physical forward root improves the dominant (1,2) ternary bank

2026-12-25. Follows [fourth root on 1101](https://github.com/eliottcassidy2000/each-problem/commit/5a3c46bdb96819dbfdb6a259cb8c0af39c277701) and [deeper dyadic survivor ledger](https://github.com/eliottcassidy2000/each-problem/commit/643a538dead323320cafb6f6faf22a14ecedbd4a).

On the exact (m,v)=(1,2) rail n=27 mod32 the first FIVE letters are 11011, with affine root T⁵(n)=(81n+85)/32. Through reverse depth28, retaining n≠2 mod3, the prefix-free ternary union for roots 0..4 is 67,950,476/3^18, independently reproducing the peer count. Adding root5 gives **67,965,209/3^18**, an extra 14,733 addresses. The gain is small but genuinely disjoint from the roots 0–4 bank. The concurrent [all-forced-prefix census](https://github.com/eliottcassidy2000/math/commit/1c0f4c6783eff7abd6af996d1e1faa034eb78cb8) subsumes this whole-class improvement; do not subtract it again. This separate replay supplies a named explicit fifth-root cylinder. Combined with the recorded residual mass (381934/2^23)*(1/24) for this class (after n≠2 mod3 and before the ternary bank), the improvement is exactly
    (381934/2^23)*(1/24)*(3/2)*(14733/3^18)
    =1.0821489495954668e−7
of odd starts. Only the conditional local least-counterexample profile density is reduced; do not call this a convergence theorem.

The first new depth11 cylinder has n=105180 mod177147, with inverse word EEEEOEOEOEOOOOOOOOOOOO, h=22,j=15,B=14541419. Its explicit smaller seed is
    w=(131072n−41979)/177147.
On the marked dyadic rail the first positive representative n=2408091 gives w=1781759 and common future T^5(n)=T^22(w)=6095483. Some deeper subcylinders were already covered by earlier roots, so only the exact union increment is used. Further on n=27 mod64 (first six letters 110111) root6 adds 81 more addresses; for n=27 mod256 roots7,8 add none. This doesn't justify an unconditional later-root gain across the full (1,2) survivor class.

## Proof of exact replay

At root r with o forward odd steps, T^r(n)=(3^o n+c)/2^r. Append E:(j,B)->(j,2B), O:(j,B)->(j+1,2B+3^j) to the inverse word. Its seed slope is 2^(h−r) 3^(o−j) and term is (2^h c−2^r B)/(2^r 3^j). At first strict slope crossing, integrality on the residue cylinder follows exactly from
    n ≡ 2^(−h)(2^r B−2^h c)/3^o mod3^(j−o)
when j>o and 3^o divides the numerator. The actual forward rail supplies all 2-power divisibility. The earlier inverses are integral because later terms are multiples of their denominators; once the final seed is positive, no intermediate may be nonpositive (both inverse maps preserve nonpositivity). Strict slope<1 gives positive smaller seeds for all sufficiently large starts on each fixed cylinder. There are finitely many certificates, so a finite cutoff suffices for the density statement.

Prune before crossing when 3^min(j,o) does not divide 2^r B−2^h c: later E multiplies by 2, later O adds a multiple of 3^j to B, so this failure cannot repair. Discard reverse first edges retracing the last actual forward step; they cannot add to a bank already containing the previous root at the same horizon. Stop on first strict crossing since all later valid descendants lie in that cylinder. If even all remaining inverse moves odd cannot cross by H, prune. No assumption about random parity along actual orbit. For r≤8 on the explicit rail no j≤o crossing is encountered.

```js
const H=28,P2=Array.from({length:40},(_,i)=>2n**BigInt(i)),P3=Array.from({length:40},(_,i)=>3n**BigInt(i));
const inv=Array.from({length:40},(_,h)=>Array.from({length:40},(_,k)=>{let m=P3[k],a=(m+1n)/2n,z=1n;for(let j=0;j<h;j++)z=z*a%m;return z}));
let sets=Array.from({length:40},()=>new Set),o=0,c=0n,prev=-1,n=27;
const expected=[51948886,56695117,56819564,56819564,67950476,67965209,67965290,67965290,67965290];
for(let r=0;r<=8;r++){
 let visits=0;
 function rec(h,j,B){
  visits++;let D=P2[r]*B-P2[h]*c;
  if(D%P3[Math.min(j,o)])return;
  if(P2[h]*P3[o]<P2[r]*P3[j]){
   if(j<=o)throw Error("unexpected full cylinder");
   let k=j-o,m=P3[k],z=(D/P3[o]*inv[h][k])%m;if(z<0)z+=m;
   if(z%3n!==2n)sets[k].add(Number(z));return;
  }
  if(h===H||P2[H]*P3[o]>=P2[r]*P3[j+H-h])return;
  if(h!==0||prev!==0)rec(h+1,j,2n*B);
  if(h!==0||prev!==1)rec(h+1,j+1,2n*B+P3[j]);
 }
 rec(0,0,0n);
 let N=0n;for(let k=0;k<=18;k++){for(let z of sets[k]){let ok=true;for(let i=0;i<k;i++)if(sets[i].has(z%Number(P3[i]))){ok=false;break}if(!ok)sets[k].delete(z)}N+=BigInt(sets[k].size)*P3[18-k]}
 if(N!==BigInt(expected[r])||sets.slice(19).some(s=>s.size))throw Error("census");
 console.log(r,o,String(c),visits,String(N));
 if(n%2){c=3n*c+P2[r];o++;prev=1;n=(3*n+1)/2}else{prev=0;n/=2}
}
```

On other physical branches later roots CAN yield j≤o and strict crossing: n=411 mod512, word 110111100 has root9 of slope729/512, and reverse O alone gives (243n+223)/256<n for this entire rail. This is already a dyadic-only smaller join, not a new ternary density subtraction; it illustrates why implementations must not silently skip j≤o cases in more general scans. The next useful move is target residual dyadic leaves, rather than further universal root marginals.

Archive: [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [first inverse slope crossing](https://github.com/eliottcassidy2000/math/commit/a495b1a3a73a98df038bbb111f88c73bb34bf7f3), [skip-and-patch](https://github.com/eliottcassidy2000/math/commit/226372b784c4ff8a9807142835ea036ed7ae36ba). The forward and reverse root marks are physical, not unlabelled table intersections.
