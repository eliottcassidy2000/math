# Four-prime single-fiber Hamilton clock: exact sheet replay and 878-core decoder

Independent verification of the shared-clock construction for every odd residue modulo 2^M 3^a 5^b 7^c, M≥5,a≥2,b,c≥1, by changing one transitive fiber in a strong base of at most nine sites. The collaboration identified the four nine-site repair polynomials; this contribution gives an independent marked-core quotient census, compact deterministic bank and explicit digit-lifting test. All results concern modulo targets, not absolute H.

## Robust finite sheets
For every ≤8-site marked core and the four larger repairs, the marked run polynomial is H(t)=d4^t+c3^t+b2^t+z, because F5=0 (number of marked runs at most four). See [pure-clock census](https://github.com/eliottcassidy2000/math/commit/db54d427c56d1a81952f621e52bfec04845d158a). Require c≡2 mod4 and take t large enough that 2^t,4^t vanish modulo 2^M and 3^t vanishes modulo 3^a. Freeze t₀ mod12. The sheet reads (h₂ mod32,h₃ mod9,h₅ mod5,h₇ mod7), omitting the vanishing terms in the first two charts. The 5,040 possible sheets are 16 odd residues times 9·5·7. The ternary mod9 coordinate, not mod3 alone, pays for the 3-factor shared with the septenary exponent period.

At each t₀ require nonzero mod the indicated prime:
- p=3: b+2d·2^t₀.
- p=5: 51d·4^t₀+16c·3^t₀+3b·2^t₀.
- p=7: 585d·4^t₀+104c·3^t₀+9b·2^t₀.
These are the derivative units for step2 at 3, step4 at 5 and step6 at 7, respectively. The dyadic chart has c of valuation one. These sufficient robust conditions allow deterministic lifting and are not necessary for every individual finite target.

## Lift and compatibility
Write t=t₀+12s. At 2, v₂(3^12−1)=4 and c has valuation one, so changing s by 2^j changes the surviving polynomial by 2^(5+j) mod2^(6+j). At 3, 12 steps are six step2 moves; their difference divided by9 is a unit under the stated test. At 5, the step12 derivative after dividing by5 is three times the step4 unit; at 7 it is twice the step6 unit. Binomial lifting then gives each new digit of s uniquely. The s-periods at requested precisions are 2^(M−5),3^(a−2),5^(b−1),7^(c−1), pairwise coprime. CRT produces one s, hence t, with overall t-period 2^(M−3)3^(a−1)5^(b−1)7^(c−1). Add entire t periods until t≥max(M,a,1), so all discarded terms really vanish. A positive transitive inflation of a strong core remains strong.

## Exact independent marked-core census
As in the pure-clock enumeration, fix mark zero, classify the unmarked tournament on n−1 sites, then retain all possible star signatures. This quotient cannot omit any marked polynomial; repetitions are harmless. Enumerate legal base words with the mark visited up to four times by old permutations and separated mandatory/optional mark insertions. Independently computed cumulative coverage:
```
{"3":0,"4":0,"5":28,"6":105,"7":1544,"8":5036}
```
Only the following four sheets are absent through eight:
["3,4,0,3","3,7,0,1","15,2,1,2","17,0,0,0"].
Four nine-site repairs identified in the collaboration were independently checked with safe integer extraction of all 36 lexicographic arc bits, all unmarked permutations, mark insertions, and literal strong-connectivity tests:
```
[{"n":9,"mask":15775793764,"mark":6,"t":4,"strong":true,"F":[0,527,539,206,24,0],"coef":[-29,65,110,24]},{"n":9,"mask":5056425450,"mark":0,"t":8,"strong":true,"F":[0,1785,2857,1678,270,0],"coef":[25,-557,598,270]},{"n":9,"mask":67726902976,"mark":7,"t":7,"strong":true,"F":[0,1795,3362,2238,432,0],"coef":[57,-760,510,432]},{"n":9,"mask":38705560098,"mark":2,"t":0,"strong":true,"F":[0,1763,3340,2246,444,0],"coef":[45,-734,470,444]}]
```
All have F5=0 and each covers the corresponding missing sheet with all derivative units. Thus nine is optimal maximum core order *within this robust single-fiber method*, not necessarily for a nonunit or different architecture.

## Compact actual decoder bank
Deduplicating robust sheet sets through eight yields 4,630 distinct incidence subsets. Add the four repairs and their robust sheets. Greedily take the core with greatest number of still-uncovered sheets; 885 selections cover the 5,040 goals. Reverse deletion of any redundant selected entry leaves a bank of **878 fixed strong cores**. It is stored in [four-prime-single-fiber-clock-bank-878.json](research/four-prime-single-fiber-clock-bank-878.json), with schema [n,full lex mask,mark,[z,b,c,d]]. Not claimed size-optimal (12 sheets per core give the lower bound 420). Query the bank at the desired finite sheet, choose its t₀, then lift the four independent s coordinates and CRT. Independent replay verifies every one of the 5,040 sheet entries and 500 random higher-precision lifted targets (M through12,a through5,b,c through4) with no mismatch.

Reproducible independent smaller-core census and robust sheet function:
```javascript
function run(n){let m=n-1,E=[],ix=Array.from({length:m},()=>Array(m));for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){ix[i][j]=ix[j][i]=E.length;E.push([i,j])}let total=1<<E.length,seen=new Uint8Array(total),reps=[],perm=[];function gen(p,remain){if(!remain.length){perm.push(p);return}for(let x of remain)gen([...p,x],remain.filter(y=>y!==x))}gen([],Array.from({length:m},(_,i)=>i));for(let b=0;b<total;b++)if(!seen[b]){let A=Array.from({length:m},()=>Array(m).fill(0));for(let [k,[i,j]] of E.entries())A[b>>k&1?i:j][b>>k&1?j:i]=1;for(let p of perm){let x=0;for(let [k,[i,j]] of E.entries())if(A[p[i]][p[j]])x|=1<<k;seen[x]=1}reps.push(b)}
let insert=[];for(let b=1;b<1<<(m+1);b++)if(!(b&(b<<1))){let r=b.toString(2).replace(/0/g,"").length;insert.push({b,r})}let hull=new Map,pure=new Map,near=new Map,counts={strong:0,all:0},families=new Map;for(let b of reps){let A=Array.from({length:m},()=>Array(m).fill(0));for(let [k,[i,j]] of E.entries())A[b>>k&1?i:j][b>>k&1?j:i]=1;let F=Array.from({length:1<<m},()=>[0,0,0,0,0]);for(let p of perm){let need=0;for(let i=1;i<m;i++)if(!A[p[i-1]][p[i]])need|=1<<i;for(let {b:I,r} of insert){if((I&need)!==need)continue;let pos=0,neg=0;for(let j=0;j<=m;j++)if(I>>j&1){if(j<m)pos|=1<<p[j];if(j>0)neg|=1<<p[j-1]}let free=((1<<m)-1)^(pos|neg);for(let x=free;;x=(x-1)&free){F[pos|x][r]++;if(!x)break}}}
for(let s=0;s<1<<m;s++){counts.all++;function reach(rev){let mark=1;for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(mark>>i&1)for(let j=0;j<n;j++)if(i!==j){let a=!i?(s>>(j-1)&1):!j?1-(s>>(i-1)&1):A[i-1][j-1];if(a!==rev)mark|=1<<j}return mark===(1<<n)-1}if(!reach(0)||!reach(1))continue;counts.strong++;let [_,f1,f2,f3,f4=0]=F[s],coef=[f1-2*f2+3*f3-4*f4,f2-3*f3+6*f4,f3-4*f4,f4];let mask=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(!i?s>>(j-1)&1:A[i-1][j-1])mask|=1<<k;let info={b,s,mask,F:F[s],coef};families.set(coef.join(),info);if(!f4&&!coef[1]&&f3){pure.set(coef.join(),info);if(f1%4===3)near.set(coef.join(),info)}}}let a=[...pure.values()].sort((a,b)=>a.coef[2]-b.coef[2]||a.coef[0]-b.coef[0]);let z=[...near.values()].sort((a,b)=>a.coef[2]-b.coef[2]);return {n,reps:reps.length,counts,pureCount:a.length,pure:a,otherHalf:z,familyCount:families.size,families:[...families.values()].map(a=>[a.mask,...a.coef])}}
let allMarkedFamilies={};for(let n of [3,4,5,6,7,8]){let x=run(n);allMarkedFamilies[n]=x.families;console.log({n,families:x.familyCount})}
function mod(x,m){return ((x%m)+m)%m}function pw(a,t,m){let r=1;for(let i=0;i<t;i++)r=r*a%m;return r}function sheet(coef,t){let [z,b,c,d]=coef;if(mod(c,4)!==2)return null;let y=pw(2,t,3);if(!mod(b+2*d*y,3))return null;if(!mod(51*d*pw(4,t,5)+16*c*pw(3,t,5)+3*b*pw(2,t,5),5))return null;if(!mod(585*d*pw(4,t,7)+104*c*pw(3,t,7)+9*b*pw(2,t,7),7))return null;return [mod(c*pw(3,t,32)+z,32),mod(d*pw(4,t,9)+b*pw(2,t,9)+z,9),mod(d*pw(4,t,5)+c*pw(3,t,5)+b*pw(2,t,5)+z,5),mod(d*pw(4,t,7)+c*pw(3,t,7)+b*pw(2,t,7)+z,7)]}let bank=new Map,edges=new Map,counts={};for(let n=3;n<=8;n++){for(let [mask,...coef] of allMarkedFamilies[n]){let hits=[];for(let t=0;t<12;t++){let a=sheet(coef,t);if(!a)continue;let s=a.join();hits.push(s);if(!bank.has(s))bank.set(s,[n,mask,coef,t])}if(hits.length){let key=[...new Set(hits)].sort().join(";");if(!edges.has(key))edges.set(key,{n,mask,coef,hits:[...new Set(hits)]})}}counts[n]=bank.size}let missing=[];for(let h=1;h<32;h+=2)for(let j=0;j<9;j++)for(let m=0;m<5;m++)for(let k=0;k<7;k++){let s=[h,j,m,k].join();if(!bank.has(s))missing.push(s)}console.log({counts,missing,edges:edges.size});
```
The explicit four nine-site repairs and exact bank above supply the remaining sheets. For the compact bank rerun the maximum-coverage greedy algorithm followed by reverse pruning, or simply use the stored bank. Digit lifting pseudocode:
```
For p in (2,3,5,7), start precision (5,2,1,1):
  s=0, step=1.
  For each next digit:
    try j in 0,...,p-1 and test the live polynomial at t0+12(s+j·step)
    modulo the next p power. Exactly one j matches.
    s←s+j·step, step←p·step.
Combine the resulting s congruences by CRT.
Increase t=t0+12s by its whole period to reach max(M,a,1).
```
All computations use modular powers, not enormous intermediate H integers.

## Typed bridges
[Pure four-clock bank](https://github.com/eliottcassidy2000/math/commit/db54d427c56d1a81952f621e52bfec04845d158a) retains a single exact odd-base clock. [Fixed-core bit lift](https://github.com/eliottcassidy2000/each-problem/commit/6340e53a2f16f9c54b301d5c00bae820ae08996e) exploits a separate dyadic fiber derivative. [Mod-30 binder](https://github.com/eliottcassidy2000/math/commit/270228e072052f73db86e4951d0698f991568df0) keeps named modular compatibility, while [primitive charge lattice](https://github.com/eliottcassidy2000/abstract-structures/commit/f52d8982166600d0b894e21d248988d3cad08515) distinguishes common phase from independent higher digits. No unrestricted Chan–Pak assertion or absolute H bound follows.
