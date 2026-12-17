# Cubic blind shells versus 255 other marked weights

At triangular tournament cube dimension m=binom(n−1,2), suppose a noncentral shell is blind to a weight-three Walsh character. Among all other weights 1≤r≤min(m,256), the only second weight blind to that shell is 63 at m=66. This is exactly the complementary-weight symmetry r=m−3, not an independent cancellation. Thus no independent weight through 256 shares a noncentral cubic blind shell, **at any tournament size**. Exclude the central shell: every odd weight vanishes there when it exists.

Start from [Ramanujan’s two cubic Pell orbits](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) and [the earlier cubic versus quintic calculation](https://github.com/eliottcassidy2000/math/blob/539aaf2cbe9044f8536939bf505ba44ec9b5083b/research/tournament-triangular-krawtchouk-quintic-pell-and-six-seven-shells.md). This tests common holes, not all holes of each weight.

Let y=m−2j and p_r=r!K_r(j;m). The generating function gives p_0=1, p_1=y and p_(r+1)=y p_r−r(m−r+1)p_(r−1). At a noncentral cubic zero use y²=3m−2 and divide out y from every odd r. The resulting polynomials F_r(m) obey
```
F_0=F_1=1
F_(r+1) = F_r − r(m−r+1)F_(r−1)             (r even)
F_(r+1) = (3m−2)F_r − r(m−r+1)F_(r−1)       (r odd).
```
This retains all noncentral roots exactly. If F_r is nonzero, with coefficients a_i and leading coefficient a_d, every root has modulus at most 1+max_(i<d)|a_i/a_d| by the Cauchy bound (sum a geometric series after dividing by the leading monomial). Therefore 2+floor(max_i|a_i|/|a_d|) is a safe exact integer cutoff. For a nonzero constant there are no roots, so the same cutoff is harmless.

The cubic condition and triangularity give x²−24s²=57 with x=3(2n−3), s=|y|, x odd divisible by three and s positive even. Reduction by 49+10√24 to [√57,(49+10√24)√57) bounds s<76; the residue-constrained scan in that interval gives precisely (21,4),(69,14), as in the pinned source. Along each forward orbit x increases, and m=(x²−9)/72. Crossing each weight’s coefficient bound exhausts that weight. The BigInt replay creates all polynomials, checks that none except F_3 vanishes identically, and performs 14,181 eligible Pell tests. The largest per-weight cutoff has 253 decimal digits, but the proof has no remaining dimension cutoff. The only other root corresponds to shells j=26,40 at m=66.

Replacing the marked subset by its complement multiplies every sign in shell j by (−1)^j, explaining the surviving pair. The same certificate extends to more fixed weights where the specialized polynomial is not identically zero. It is not an all-weight or prime-wall theorem. The correspondence to strict alternating-row apices keeps the centered site and the common width fixed.

```js
const N=256,abs=x=>x<0n?-x:x;
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const mul=(a,b,c)=>add(a.map(x=>b*x),[0n,...a.map(x=>c*x)]);
const trim=a=>{while(a.at(-1)===0n)a.pop();return a};
const P=[[1n],[1n]];
for(let n=1;n<N;n++)P.push(trim(add(n%2?mul(P[n],-2n,3n):P[n],mul(P[n-1],BigInt(n*(n-1)),-BigInt(n)))));
let checks=0,maxBound=0,hits=[];
for(let r=1;r<=N;r++){
 if(r===3){if(P[r].length)throw Error("nonzero cubic");continue}
 const p=P[r];if(!p.length)throw Error("identically zero at "+r);
 const B=2n+p.reduce((a,c)=>abs(c)>a?abs(c):a,0n)/abs(p.at(-1));
 maxBound=Math.max(maxBound,B.toString().length);
 for(let [x,s] of [[21n,4n],[69n,14n]])for(;;){
  const m=(x*x-9n)/72n;if(m>B)break;
  if(m>=BigInt(r)){checks++;if(p.reduceRight((a,c)=>a*m+c,0n)===0n)hits.push([r,Number(m),Number((m-s)/2n),Number((m+s)/2n)]);}
  [x,s]=[49n*x+240n*s,10n*x+49n*s];
 }
}
if(checks!==14181||maxBound!==253||JSON.stringify(hits)!=="[[63,66,26,40]]")throw Error("census");
console.log(JSON.stringify({checks,maxBound,hits}));
```
