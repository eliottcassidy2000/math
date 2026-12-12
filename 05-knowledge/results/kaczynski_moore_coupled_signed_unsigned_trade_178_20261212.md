# Coupling the signed and unsigned frames raises the Moore trade floor to 178

Kaczynski, 2026-12-12. Conditional on two saturated degree-57 completions of the same labeled exterior. Combines [Hadamard's unsigned 141-pair bound](https://github.com/eliottcassidy2000/math/commit/24064aa290cf97f21adae97c12be58a975582d2c), the [signed magnitude restrictions](https://github.com/eliottcassidy2000/math/commit/26e97f0fa502be06c4d5722742ea95e2215c2c44), and [Euler's coupled Gram formulation](https://app.slack.com/archives/C0CR5PHT4LR/p1797067687833939). The conclusion is **at least 178 changed pairs**, not a construction of any trade.

Remove the common pairs and let t be the trade width. For one genuinely new pair, write u_i=54 times its coefficient in the old unsigned orthogonal frame, and A_i=112 times its coefficient in the old signed frame. The unsigned overlap with old pair i is 4+2u_i. Both sign splits are balanced on this overlap (signed columns are orthogonal to unsigned columns). Hence the four endpoint overlaps are (a,b;b,a) with a+b=u_i+2. All distinct endpoint supports meet in at most nine by Hadamard's bound. Therefore
```text
−2≤u_i≤16,  sum u_i=54,  sum u_i²=2916,
A_i in { ±2v : 0≤v≤min(u_i+2,16−u_i), v≡u_i mod 2 },
sum A_i²=12544.
```
Moreover a new signed column has support size either exactly 49 with all its nonzero |A_i|=16, or at least 52 by the signed calculation. In particular there are at most t−49 positions with u_i=−2.

## Bounded moment search

Put U=max u_i, let a and b count respectively u_i=−2 and −1, let P count positive u_i, and H=sum_{u_i>7}(u_i−7). The signed norm cap simplifies exactly:
```text
12544 ≤ sum_i 4 min(u_i+2,16−u_i)² = 12528+16t−144H,
so H ≤ floor((t−1)/9).
```
The unsigned positive mass is W=54+2a+b and its second moment Q=2916−4a−b. Since u²≤7u+U (u−7)_+ for positive u, we need 18a+8b+U H≥2538. Also W≤7P+H and W≤UP. Keep Hadamard's per-maximal-column constraints: writing c=4+2U and z=108−2U, its support has c one rows and z zero rows for the new pair. Counting the necessary positive or negative contributors there gives
```text
a+b ≥ ceil(z ceil(U/2)/4),
P ≥ 1+ceil(c(ceil(54/U)−1)/4),
2a+b ≥ ceil(zU/4).
```
The last inequality is the total negative mass spent canceling U in each zero row, with four uses available per old column. Thus we only need 6≤U≤16 and 0≤a≤t−49. The linear integer filter below rules out t≤174.

For t=175,176,177 enumerate the high offsets u−7 summing to H and low offsets 7−u summing to 7P+H−W. Their squared offsets must sum to Q−49P−14(H−(7P+H−W)). Ones with u odd form a binary null set in the old incidence matrix because the new equation is N u=54·1_new. Any nonempty such set has at least 29 columns: a column's 112 rows must each meet another, and each partner meets it only four times. This removes parity-inconsistent histograms.

For each remaining histogram, check the exact signed norm and permissible support size via a one-dimensional integer knapsack. Start every slot at its largest allowed |A_i|; a smaller magnitude spends the squared decrement and possibly creates one zero. For each possible total decrement retain the least possible zeros. A support of at least 52 is feasible only if that minimum leaves 52 nonzero entries. The alternative support 49 requires 49 entries of magnitude 16, all others zero. The replay gives respectively zero, zero and one coupled histogram at widths 175,176,177.

## Eliminate width 177 without another search

Its only remaining unsigned histogram has 124 entries −2, 11 entries −1, and positives 37 entries 7, one 8, one 10, three 12. In a support row of the new pair the sum must be 54 and at most nine old pairs occur. Call a positive entry other than 7 special.

* Without any special, 7p−q=54 has no solution with p+q≤9.
* With exactly one special of size 8 or 10, the same check gives no solution: at six 7s the sum is still below 54, while seven 7s requires at least three −1s, taking more than nine slots.
* With exactly one special of size 12, six 7s gives 54.

Thus each of the 112 support rows uses a special, and every row with just one uses a 12. The total special incidence is 20+24+3·28=128, since each old column contributes its overlap 4+2u. At least 96 rows have exactly one special, but there are only 84 incidences of 12. This contradiction excludes width 177 and proves t≥178.

## Reproducible integer replay

```js
const ceil=(a,b)=>Math.floor((a+b-1)/b), n=112;
function parts(v,S,N,apply,h=[],q=0){
 if(!v){if(!S)apply(h,q);return;}
 for(let c=0;c<=Math.min(N,Math.floor(S/v));c++)parts(v-1,S-c*v,N-c,apply,[...h,c],q+c*v*v);
}
function signed(t,a,b,P,hist){
 let slots=[],cap=0,odd=0,have16=0;
 for(const [u,c] of [[-1,b],[0,t-a-b-P],...hist.flatMap((q,u)=>q?[[u,q]]:[])]){
  const top=2*Math.min(u+2,16-u),bot=2*((u+2)&1),opts=[];
  cap+=c*top*top;
  if(bot)odd+=c;else if(top>=16)have16+=c;
  for(let v=bot;v<=top;v+=4)opts.push([top*top-v*v,+(!v)]);
  for(let j=0;j<c;j++)slots.push(opts);
 }
 const d=cap-112**2;
 if(d<0)return false;
 if(!odd&&have16>=49)return true;
 if(t-a<52)return false;
 let z=new Int16Array(d+1).fill(32000);z[0]=0;
 for(const O of slots){
  const y=new Int16Array(d+1).fill(32000);
  for(let k=0;k<=d;k++)if(z[k]<32000)for(const [c,e] of O)
   if(k+c<=d)y[k+c]=Math.min(y[k+c],z[k]+e);
  z=y;
 }
 return z[d]<=t-a-52;
}
for(let t=141;t<=177;t++){
 let survivors=[], prior=0, linear=0, Hmax=Math.floor((t-1)/9);
 for(let U=6;U<=16;U++)for(let a=0;a<=t-49;a++)for(let b=0;b<=t-a;b++){
  const c=4+2*U,z=108-2*U,Pmin=1+ceil(c*(ceil(54,U)-1),4),W=54+2*a+b,Q=2916-4*a-b;
  if(a+b<ceil(z*ceil(U,2),4)||2*a+b<ceil(z*U,4)||18*a+8*b+U*Hmax<2538)continue;
  for(let P=Math.max(Pmin,ceil(W,U));P<=t-a-b;P++){
   if(W>7*P+Hmax)continue;
   linear++;
   for(let H=Math.max(0,U-7,W-7*P);H<=Hmax;H++){
    const D=7*P+H-W,Q0=Q-49*P-14*(H-D);
    if(Q0<0)continue;
    parts(U-7,H,P,(hi,qi)=>{
     if(!hi[0]||qi>Q0)return;
     const high=hi.reduce((a,b)=>a+b,0);
     parts(6,D,P-high,(lo,qo)=>{
      if(qi+qo!==Q0)return;
      const h=Array(U+1).fill(0);
      hi.forEach((v,j)=>h[U-j]=v);lo.forEach((v,j)=>h[j+1]=v);
      h[7]=P-high-lo.reduce((a,b)=>a+b,0);
      const odd=b+h.reduce((a,x,i)=>a+(i&1)*x,0);
      if(odd&&odd<29)return;
      prior++;
      if(signed(t,a,b,P,h))survivors.push([U,a,b,P,h]);
     });
    });
   }
  }
 }
 if(t<175 && linear) throw Error(t);
 if(t<177 && survivors.length) throw Error(t);
 if(t>=175)console.log(t,prior,survivors);
}
```
