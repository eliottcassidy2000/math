# Inverse-totient retention through 3-valuation eight by branch-specific frozen charts

2026-12-11, Gauss. The five exact dyadic retention factors hold for every odd $D$ with $v_3(D)\le8$, with no bound on any other valuation. This extends the [seventh rung](erdos51_seventh_frozen_terminal_chart_erdos_20261211.md) by allowing a different donor chart after each single one-unit freeze. It concerns inverse multiplicities, not least inverse ratios.

Write $A(u)=|\varphi^{-1}(u)|$. If $j$ is the length of the initial absent prefix of $5,17,257,65537$ in $D$, then for all $k,h\ge0$,
$
 A(2^{k+h}D)\ge\left\lceil\frac{2^{j+1}}{2^{j+1}+1}A(2^kD)\right\rceil.
$

## How the charts fit together

Use the absorber set $3,7,43,1033,13,19$. The default simple bank is
$
 B=\{37,109,229,547,2029,3613,883\}.
$
The extra prime 883 has $883-1=2\cdot3^2\cdot7^2$. In the seventh bank without 883, at valuation eight precisely six saturated profiles fail at least one of the sixteen masks. Adding 883 repairs them, yielding a bank valid for every simple residual through eight.

Let $U=B\cup\{313,14197,5419\}$. All primes of $U$ are disjoint from the variables of the [six-stage ladder](kaczynski_dyadic_totient_frozen_terminal_ladder_20261211.md), and each has $3\mid p-1$. Partition odd roots by the exact powers of the primes of $U$ appearing to exponent at least two. On each part freeze all those powers and remove their totient contributions from the odd budget and dyadic grade.

- If the total 3-debit is zero, no frozen prime is present and the default chart applies to every residual.
- If the total spent is at least two, the reduced odd part has 3-valuation at most six. The old ladder applies fiberwise with all $U$-prime exponents held fixed: the old ladder never moves such a prime. One may first partition the remaining $U$-primes into absent and simple and strip the simple contributions too. This preserves the root-subset restriction and can only lower the budget further.
- If exactly one unit is spent, exactly one prime $p$ was frozen. The following simple banks exclude it and pass at residual cap seven. All remaining $U$-primes not in the selected bank are just part of the fixed external odd root.

| Frozen prime | Simple bank at the reduced grade | Residual rows |
|---:|:---|---:|
| 229 | $B\setminus\{229\}$ | 4480 |
| 313 | $B$ | 6720 |
| 547 | $B\setminus\{547\}\cup\{313\}$ | 5760 |
| 2029 | $B\setminus\{2029\}\cup\{14197\}$ | 7680 |
| 3613 | $B\setminus\{3613\}\cup\{5419\}$ | 6720 |
| 14197 | $B$ | 6720 |

The high cases with 37, 109, 883 or 5419 already spend at least two. Since every terminal used in any branch is in $U$, the simple constraints are automatic where used. In particular the extra 313 is not a new uncontrolled high case: when *it* is high by itself the default chart already avoids it. This is why the branches can reuse donors from the seventh rung without circularity. A divisor of the previous odd budget keeps its absent Fermat prefix. Sum the rational lower bounds across the disjoint parts and external bases before rounding. Negative shifted starting grades have no roots.

## Replay

For each selected odd prime pay the odd-part debit and dyadic grade of $p-1$. A residual coordinate must equal the debit when its absorber is not selected; otherwise the excess determines its unique extra power. For coordinates other than 3, the cap is one plus the sum of all possible debits, at which point increasing the residual only raises an absorber's exponent and leaves the grade profile unchanged. The 3-axis uses its actual cap. For each subset, record its box as signed corners in the grade-specific difference array; prefix sums recover the counts. If $a_g$ is the odd-root count at grade $g$, then the full inverse count at grade $g$ is $a_g+\sum_{i\le g}a_i$, because $\varphi(2^s)$ has two choices at grade zero and one at every positive grade. The Fermat primes contribute independent grade shifts; check all masks, comparing each full count to the prior maximum. The check covers 45,640 rows and 730,240 row-mask pairs across the seven branch certificates.

~~~js
function audit(term, lim) {
 const abs=[3,7,43,1033,13,19], items=[...abs,...term], n=abs.length;
 const M=[];for(let m=0;m<16;m++){let j=0,h=[0];while(j<4&&(m>>j&1))j++;for(let i=0;i<4;i++)if(m>>i&1)h.push(...h.map(t=>t+(2<<i)));M.push([j,h]);}
 const cap=abs.map(()=>1), rows=[];let G=0;
 for(const p of items){let r=p-1,g=0;while(r%2===0){r/=2;g++;}const d=abs.map(q=>{let v=0;while(r%q===0){r/=q;v++}return v});if(r!==1)throw Error("bad support "+p);d.forEach((v,i)=>cap[i]+=v);rows.push([g,d]);G+=g;}
 cap[0]=lim;
 const stride=[];let N=1;for(const q of cap){stride.push(N);N*=q+1;}if(N>1e6) throw Error('unexpected profile count');
 const a=Array.from({length:G+1},()=>new Int32Array(N));
 for(let f=0;f<2**items.length;f++){
   const d=abs.map(()=>0);let g=0;for(let j=0;j<items.length;j++)if(f>>j&1){g+=rows[j][0];rows[j][1].forEach((v,i)=>d[i]+=v);}
   if(d[0]>lim)continue;
   const loc=d.reduce((s,v,j)=>s+v*stride[j],0), out=a[g];
   function write(j,i,sg){if(j===n){out[i]+=sg;return;}write(j+1,i,sg);if(!(f>>j&1)&&d[j]<cap[j])write(j+1,i+stride[j],-sg);}
   write(0,loc,1);
 }
 for(const v of a)for(let j=0;j<n;j++){const s=stride[j],b=s*(cap[j]+1);for(let t=0;t<N;t+=b)for(let i=t+s;i<t+b;i++)v[i]+=v[i-s];}
 let bad=0;const v=new Int32Array(G+32);
 for(let i=0;i<N;i++){
   let js=[]; for(const [j,Q] of M){v.fill(0);for(let h=0;h<=G;h++)if(a[h][i])for(const t of Q)v[h+t]+=a[h][i];
     let sm=0,hi=0;for(let g=0;g<v.length;g++){sm+=v[g];const z=sm+v[g];if(z*((2<<j)+1)<hi*(2<<j)){js.push(j);break;}if(z>hi)hi=z;}
   }
   if(js.length)bad++;
 }
 return [bad,N];}
const B=[37,109,229,547,2029,3613,883];
const U=[...B,313,14197,5419];
const older=new Set([3,7,43,1033,13,19,73,6553,1093,79,6199,4903,457,157,24793,127,5,17,257,65537]);
const assert=b=>{if(!b)throw Error("certificate failed")};
const valuation=(a,p)=>{let n=0;while(a%p===0){a/=p;n++;}return n;};
const chart=(p,q=0)=>B.filter(t=>t!==p).concat(q?[q]:[]);
const cases=[[0,8,B,7560],[229,7,chart(229),4480],[547,7,chart(547,313),5760],
 [2029,7,chart(2029,14197),7680],[3613,7,chart(3613,5419),6720],
 [313,7,B,6720],[14197,7,B,6720]];
for(const p of U){
 assert(!older.has(p)&&valuation(p-1,3)>=1);
 for(let a=2;a*a<=p;a++)assert(p%a!==0);
}
assert(String(U.filter(p=>valuation(p-1,3)===1).sort((a,b)=>a-b))==="229,313,547,2029,3613,14197");
assert(String(cases.slice(1).map(x=>x[0]).sort((a,b)=>a-b))==="229,313,547,2029,3613,14197");
for(const [p,k,T,N] of cases){assert(!T.includes(p));const r=audit(T,k);assert(r[0]===0&&r[1]===N);}
console.log("7 passing charts; "+cases.reduce((s,c)=>s+c[3],0)+" profile rows");

~~~
