# Third differences mod 3 split by a prime-residue majority rule

Use depth from **prime labels**: g_i=p_(i+1)−p_i are the first differences, h_i=|g_(i+1)−g_i| the second, and t_i=|h_(i+1)−h_i| the third. Work beyond the prime 3. Exact depth-three divisibility runs reduce to two local modes, not to a single congruent-prime run. This extends the archive's [first-row prime screen](https://github.com/eliottcassidy2000/math/blob/045c805a48796ed32bab01d21d6d812033d62aa2/research/gilbreath_five_tilings_and_prime_first_row_screen_20261214.md) in spirit: [the older quadratic palette](https://github.com/eliottcassidy2000/math/blob/1e1396370d14c05afb946fc87920e2fd4281f4a5/research/hardy_gilbreath_depth_two_quadratic_wheel_20261214.md) assumes an everywhere increasing gap row; here comparison signs may change.

## Exact two-mode theorem

For each triple define x_i=p_i mod 3 in {+1,−1}, and s_i=sgn(g_(i+1)−g_i). The signed difference of gaps reduces to
```
g_(i+1)−g_i ≡ x_i+x_(i+1)+x_(i+2)  (mod 3).
```
The sum is zero exactly on monochromatic triples; otherwise it is the **majority sign**. A depth-three 3-divisibility run means h_i has a common residue c over one more position than the run.

- If c=0, every input triple is monochromatic, so the entire prime-label window is one residue class.
- If c=±1, no triple is monochromatic, and each literal gap comparison sign s_i is c times the majority sign. These two conditions are also sufficient. In particular the residues can stay mixed while every third difference vanishes modulo 3. On a constant-sign segment the majority is fixed and every three-letter window contains exactly two of one color and one of the other; subtracting consecutive window counts forces period three there. The gap magnitudes on that same segment are strictly monotone. Neither fact holds for the mixed strip as a whole.

This also gives a sharp depth-two fact: h_i≡0 mod 3 if and only if its three prime labels are all the same residue mod 3. For a general odd ℓ, a depth-two divisibility run forces a constant residue in the first-gap row. If ℓ consecutive prime labels occur within that window, a nonzero residue would visit every class, so for labels greater than ℓ the stride must instead be zero.

**No residue-only bound in the mixed mode.** Any finite binary residue word without a monochromatic triple can be lifted to strictly increasing odd integers with the indicated constant nonzero h-residue. Set the signed gap increment to s_i e where e=4 for c=1 and e=2 for c=−1. Those are positive even representatives of c, so the updates give exactly the prescribed residues. Start the first gap sufficiently large in its prescribed even residue class modulo 6 to keep every gap positive. This is a literal absolute-difference realization, but not yet a prime realization. In fact **Dickson's conjecture** would realize every such word on consecutive primes: scale these offsets by T≡1 mod 3 divisible by every prime other than 3 up to the number of labels, so the selected tuple is admissible. Assign a distinct larger CRT prime to each unwanted interior offset to force its compositeness; choose these primes above the span so they do not hit selected offsets. Fix the starting residue mod 3 and apply Dickson to the selected affine prime forms in that progression. This conditional argument does not show a prescribed mixed word on actual primes unconditionally. Independently, [Shiu's theorem](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) already gives arbitrarily long actual runs in the monochromatic mode. Thus an absolute unconditional uniform cap on all such runs is false; a scale-dependent bound is a different target.

## A bounded-gap graph that keeps the actual comparison

Let W be an odd wheel divisible by 3 and B an even **full** gap cap. The state (x,g) consists of the current label residue mod W and its previous gap g, both x and x−g required to be units mod W. Add an arc to (x+g',g') when 2≤g'≤B is even, the new label is a unit, and |g'−g|≡c mod 3. A path with e arcs corresponds to e+2 odd wheel labels with literal comparison h-residue c. Every legal state path can be realized by increasing odd integers, by lifting its initial label and then adding the indicated gaps; it is not necessarily a consecutive-prime path. A directed cycle gives arbitrarily long wheel runs, and otherwise a longest-path pass in the DAG gives the exact maximum. The state graph uses B/2 possible gaps per residue, not a guessed sign sheet.

These are lengths in **input labels**; subtract three to convert any length≥3 to the number of third differences:

| Full gap cap B | Wheel through 17, c=0 | c=1 | c=2 | Actual primes above 17 and below 5 million, c=0 / c=1 / c=2 |
|---:|---:|---:|---:|---|
| 8 | 4 | 6 | 13 | 4 / 6 / 10 |
| 10 | 4 | 7 | 33 | 4 / 7 / 12 |
| 12 | 14 | 7 | 33 | 7 / 7 / 13 |
| 14 | 14 | 22 | 89 | 7 / 10 / 15 |
| 16 | 14 | 40 | 180 | 7 / 11 / 16 |
| 18 | 64 | 41 | 180 | 11 / 11 / 16 |

For B=12 the full wheel result is an unconditional bound of 30 successive third differences divisible by 3 on any actual prime corridor above 17 satisfying the gap cap. The observed c=1 maximum seven labels is attained by consecutive primes from 121327 to 121367, so that **four** successive divisible third differences are best possible in that branch and cap. Removing the cap in the finite prime scan, the largest lengths are 13 / 13 / 22. The mixed c=2 record is 22 labels from 3813773 to 3814127, i.e. 19 third differences. The classification and wheel bounds do not bound the run when gaps and location are unrestricted, and do not decide the distinguished wall.

## Exact admissible extremizers at gap caps 10 and 12

At full gap cap 10 the cap-33 wheel relaxation for c=2 tightens to **32 input labels** when testing all possible local obstructions. At cap 12 it stays **33**, but only **two** maximum-length gap words survive, and they are reversals. One is
```
6,8,6,4,2,10,8,10,2,10,2,10,2,10,8,6,4,2,4,6,8,10,8,10,8,6,4,6,8,6,4,12.
```
Enumerate gap words once, rather than once per wheel phase. For each odd prime ℓ≤31 store the occupied residue set of cumulative offsets; append a gap and reject the branch if any set fills. At most 33 labels are possible by the already proved 17-wheel bound, so primes >33 cannot obstruct admissibility, and parity already handles 2. For cap 12 the three mode maxima over all admissible words are (14,7,33) with respectively (7,2,2) extremal words. At cap 10 they are (4,7,32), with (1,2,4) extremal words. When prime labels exceed 31, these are exact upper bounds with no local-wheel constraints left out. Under Dickson every listed admissible pattern can occur as genuine consecutive primes without changing the gaps: force every unselected interior position composite by independent private CRT factors above the entire span, and apply Dickson to the selected tuple in that progression. Thus this finite gap-cap analysis reaches the precise local arithmetic obstruction. It leaves a large gap between the unconditional upper and the actual observed lower in the c=2 branch.

```js

function strips(B,c,limit){
 const ps=[3,5,7,11,13,17,19,23,29,31], full=ps.map(p=>(2**p-1)|0);
 const masks=new Int32Array(ps.length).fill(1),ct=Array(limit+1).fill(0),R=Array.from({length:limit+1},()=>new Int32Array(ps.length)),word=[];
 const next=Array.from({length:B+1},(_,g)=>Array.from({length:B/2},(_,i)=>2*i+2).filter(h=>!g||Math.abs(g-h)%3===c));
 let max=0,best=[],nodes=0,fullWords=[];
 function go(n,g,L){
  ct[n]++;nodes++;
  if(n>max){max=n;best=word.slice();fullWords=[];}if(n===max)fullWords.push(word.join(','));
  if(n===limit)return;
  scan: for(const h of next[g]){
   const U=L+h, a=R[n];
   for(let j=0;j<ps.length;j++){let w=masks[j]|(1<<(U%ps[j]));if(w===full[j])continue scan;a[j]=w;}
   const old=masks.slice();masks.set(a);word.push(h);go(n+1,h,U);word.pop();masks.set(old);
  }
 }
 go(1,0,0);return{B,c,max,best,fullWords,tail:ct.slice(Math.max(0,max-4),max+1),nodes};
}

const frames=[];for(const B of [10,12])frames.push([0,1,2].map(c=>strips(B,c,34)));
if(frames.map(t=>t.map(x=>x.max).join()).join(';')!=='4,7,32;14,7,33'||
frames[1][2].fullWords.length!==2||
frames[1][2].fullWords[0].split(',').reverse().join()!==frames[1][2].fullWords[1])throw Error('admissible modes');
console.log(frames);

```

## Replay

```js

function wheel(W,B,C){
 const g=(a,b)=>b?g(b,a%b):a,m=B/2,good=new Uint8Array(W);
 for(let x=0;x<W;x++)good[x]=g(x,W)===1;
 const ok=new Uint8Array(W*m), indeg=new Uint16Array(W*m), D=new Uint32Array(W*m), Q=[];
 for(let x=0;x<W;x++)if(good[x])for(let k=1;k<=m;k++)if(good[(x+W-2*k)%W])ok[x*m+k-1]=1;
 function edges(s,fn){
  const x=Math.floor(s/m), k=s%m+1;
  for(let j=1;j<=m;j++)if((2*Math.abs(k-j))%3===C){
   const y=(x+2*j)%W,t=y*m+j-1;
   if(ok[t])fn(t);
  }
 }
 let S=0,max=0;
 for(let s=0;s<ok.length;s++)if(ok[s]){S++;edges(s,t=>indeg[t]++);}
 for(let s=0;s<ok.length;s++)if(ok[s]&&!indeg[s]){Q.push(s);D[s]=2;}
 for(let i=0;i<Q.length;i++){let s=Q[i];max=Math.max(max,D[s]);edges(s,t=>{D[t]=Math.max(D[t],D[s]+1);if(!--indeg[t])Q.push(t);});}
 return Q.length===S?max:null;
}

function primes(N){const v=new Uint8Array(N+1),p=[];for(let i=5;i<=N;i+=2)if(i%3&&!v[i]){p.push(i);for(let j=i*i;j<=N;j+=2*i)v[j]=1;}return p;}
function audits(N){
 const p=primes(N),A=[8,10,12,14,16,18,Infinity].map(x=>[x,[null,null,null]]);
 const D=p.slice(1).map((x,i)=>x-p[i]);
 for(let j=0;j<D.length-1;j++){
  const e=Math.abs(D[j+1]-D[j])%3, majority=(p[j]+p[j+1]+p[j+2])%3;
  if((e===0)!==(majority===0)||(e!==0&&((Math.sign(D[j+1]-D[j])*majority+3)%3)!==e))throw Error("majority");
 }
 for(const [B,v] of A){let last=-1,len=0;for(let i=0;i+1<D.length;i++){
  if(p[i]<=17)continue;
  const x=D[i],y=D[i+1],c=Math.abs(y-x)%3;
  if(x>B||y>B){len=0;last=-1;continue;}
  if(c===last)len++;else{len=3;last=c;}
  if(len>(v[c]?.len??0))v[c]={len,from:p[i-len+3],to:p[i+2]};
 }}return {A,p:p.length};
}
const wheelRows=[];
for(const W of [105,1155,15015,255255]){const rr=[];for(let B=2;B<=18;B+=2)rr.push([B,...[0,1,2].map(c=>wheel(W,B,c))]);wheelRows.push([W,rr]);}
const data=audits(5000000);
if(wheelRows.at(-1)[1][5].join()!=='12,14,7,33'||data.A[2][1].map(x=>x.len).join()!=='7,7,13'||data.A.at(-1)[1].map(x=>x.len).join()!=='13,13,22')throw Error('census');
console.log({wheelRows,data});

```
