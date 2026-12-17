# Sharp span and separation for the ten-gap trigram alias

The [sharp width-ten theorem](https://github.com/eliottcassidy2000/math/blob/a40ac1e0966a995fd3cb74fc13b18bfb8546f77a/research/gilbreath-trigram-common-wheel-sharp-width-ten.md) leaves a second optimization problem: minimize the actual span while preserving both pinned three-gap ends, all directed trigrams, and different first local failure depths. At width ten:

| Prime-wheel model | Minimum prime span | Unique unordered pair |
|---|---:|---|
| Each word can choose its own start residue | **116** | A_18 and B_18 |
| Both must use the same start residue at every prime | **176** | A_33 and B_33 |

Here A_b=(1,2,4,6,b,2,4,b,2,1) and B_b=(1,2,4,b,2,4,6,b,2,1). Both pairs first fail at depths 4 and 3 respectively. At span 116 the words are individually admissible, but mod 7 forces their starting primes to be respectively 6 and 4. Thus they cannot share unshifted wheel start; the obstruction is a relative address, not the order statistic.

## Proof of the span minima

As in the width proof, a difference of failure depths forces the shared first three half-gaps to be 1,2,4: any earlier failure is pinned, and 1,2,2 is excluded by mod 3. Trigrams preserve the letter multiset once the first two letters are fixed, so the middle of the second tape permutes the middle of the first. Enumerate equality patterns for the first tape, then permutations of the four free letters. There are 1,884 ordered passing pattern pairs. Filter modulus 3 with possibly different starts, then modulus 5: 182 and 78 patterns remain respectively. For each mod-3 assignment, every numerical label is in a progression beginning at its least positive representative. Enumerate actual gaps up to total half-span 88, keeping different labels distinct. The weighted counts of labels bound every branch; no size restriction other than the known witness's total span is used. The final wheel tests through 19 suffice since the two words prescribe at most 22 sites. Verify the two leading traces directly. The minimum search is finite because a span-176 witness is already known, not because a small search cutoff has been assumed for the result.

## Shortest admissible separation of the span-116 pair

Put the A_18 window first. The shortest disjoint jointly admissible separation of starts is **180**. With B_18 first it is **450**. A valid separation must be even and greater than 116; the replay checks every intervening value against all relevant primes. At separation 180, start residues 1,2,2,6,2,8,14,1 work at primes 2,3,5,7,11,13,17,19 respectively. In particular 180 is 5 mod 7, as required by the mismatched residues. All these claims concern admissibility, not existence of prime windows.

At this fixed separation, Dickson's conjecture would realize infinitely many actual consecutive-prime window pairs. For every skipped even offset in each span, assign a different guard prime greater than 296, requiring that skipped site be divisible by its guard. No desired position is forbidden by those choices, since its difference from each skipped site has magnitude below the guard and is nonzero. CRT combines the guards, and the desired forms remain admissible at all primes. This requires all 22 prescribed prime positions on one lift. [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003) gives a selected consecutive subtuple under its hypotheses, not this prescribed whole pair. Compare the [first-hit audit card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md): preserving an inventory does not preserve either the route or its register of start phases.

```js
function scan(W){
const A=[0,1,2];function g(a){return a.slice(2).map((v,i)=>a.slice(i,i+3).join(":")).sort().join(",");}
const o=[];
function fill(max){
 if(A.length<W){for(let i=0;i<=max+1;i++){A.push(i);fill(Math.max(max,i));A.pop();}return;}
 const a=A.slice(),b=a.slice(),M=a.slice(3,-3),G=g(a);function perm(i){
  if(i===M.length){if(a.join()!==b.join()&&g(b)===G)o.push([a,b.slice(),max]);return;}
  let used=new Set;for(let j=i;j<M.length;j++)if(!used.has(M[j])){used.add(M[j]);[M[i],M[j]]=[M[j],M[i]];b[3+i]=M[i];perm(i+1);[M[i],M[j]]=[M[j],M[i]];}
 }perm(0);
}fill(2);return o;}
function admiss(a,b,k,p){const r=[1%p,2%p,4%p], out=[];function ok(w){let z=0,M=1;for(let i of w){z=(z+2*r[i])%p;M|=1<<z;}return M!==(1<<p)-1;}
 function walk(){if(r.length>k){if(ok(a)&&ok(b))out.push(r.slice());return;}for(let j=0;j<p;j++){r.push(j);walk();r.pop();}}walk();return out;}
const patterns=scan(10);const p3=patterns.map(a=>[a,admiss(...a,3)]).filter(a=>a[1].length);
const p35=p3.filter(([a])=>admiss(...a,5).length);if(patterns.length!==1884||p3.length!==182||p35.length!==78)throw Error('patterns'); 
const dep=v=>{v=v.slice();for(let d=0;;d++){if(v[0]!==1||!v.length)return d;v=v.slice(1).map((x,i)=>Math.abs(v[i]-x));}};
function wheel(a,b,p,common){let mask=w=>{let s=0,M=1;for(const x of w){s=(s+x)%p;M|=1<<s;}return M;};let a0=mask(a),b0=mask(b),x=(1<<p)-1;return common?(a0|b0)!==x:a0!==x&&b0!==x;}
function get(common){
 let best=88,wins=new Map;
 for(const [[a,b,k],rr] of p35){let w=Array(k+1).fill(0);for(const x of a)w[x]++;
 for(const r of rr){const V=[1,2,4];function go(i,total){
  if(i===V.length&&i===w.length){const A=a.map(j=>V[j]),B=b.map(j=>V[j]);const ad=dep(A),bd=dep(B);if(ad===bd||![3,5,7,11,13,17,19].every(p=>wheel(A,B,p,common)))return;if(total<best){best=total;wins.clear();} if(total===best)wins.set([A.join(","),B.join(",")].sort().join("|"),[A,B,ad,bd]);return;}
  let min=0;for(let j=i+1;j<w.length;j++)min+=(r[j]||3)*w[j];
  for(let v=r[i]||3;total+w[i]*v+min<=best;v+=3)if(!V.includes(v)){V.push(v);go(i+1,total+w[i]*v);V.pop();}
 } go(3,w[0]+2*w[1]+4*w[2]);}}
 return [best,[...wins.values()]];
}
const shared=get(true),separate=get(false);
if(shared[0]!==88||separate[0]!==58||shared[1].length!==1||separate[1].length!==1)throw Error("minima");
const off=w=>{const O=[0];for(const x of w)O.push(O.at(-1)+2*x);return O;};
const A=off([1,2,4,6,18,2,4,18,2,1]),B=off([1,2,4,18,2,4,6,18,2,1]);
function first(X,Y){
 for(let h=118;h<=450;h+=2){const O=[...X,...Y.map(x=>x+h)];
  if([2,3,5,7,11,13,17,19].every(p=>new Set(O.map(t=>t%p)).size<p))return h;
 }
}
if(first(A,B)!==180||first(B,A)!==450)throw Error("separations");
```

## Prime tuples versus consecutive windows below 10^11

A separate exhaustive search for just these four extremal templates found no consecutive realization through a final prime of 10^11. The prescribed endpoints did occasionally all hit primes:

| Word | Starts with every prescribed site prime | Consecutive windows |
|---|---:|---:|
| A_18 | 1 | 0 |
| B_18 | 0 | 0 |
| A_33 | 6 | 0 |
| B_33 | 7 | 0 |

The span-116 near-hit starts at 4,765,372,877, with extra primes at offsets 20, 56, 72. Counting only prescribed endpoints would therefore give a false consecutive-prime witness. The search uses a residue wheel over 2–19, divisibility masks over 23–97, base-2 Fermat filtering, and exact trial division for any full tuple passing those filters and for all intervening sites of genuine tuples. This is a finite negative search on four words, not a limit on larger patterns.

```js

function exact(x){if(x<2)return false;if(x%2===0)return x===2;for(let d=3;d*d<=x;d+=2)if(x%d===0)return false;return true;}
function f2(n){let p=BigInt(n),e=p-1n,a=2n,v=1n;while(e){if(e&1n)v=v*a%p;a=a*a%p;e>>=1n;}return v===1n;}
function scanOne(W,limit){
 const H=[0];for(const d of W)H.push(H.at(-1)+2*d);
 const C=new Set(H),others=[];for(let i=1;i<H.at(-1);i++)if(!C.has(i))others.push(i);
 const primes=Array.from({length:96},(_,i)=>i+2).filter(exact),mask=p=>{const a=new Uint8Array(p);for(const h of H)a[(p-h%p)%p]=1;return a;};
 let R=[0],M=1,windows=[],tuple=[];
 const check=n=>{if(!H.every(x=>f2(n+x)))return;if(!H.every(x=>exact(n+x)))return;tuple.push(n);if(!others.some(x=>exact(n+x)))windows.push(n);};
 for(let n=3;n<=97;n+=2){if(H.every(x=>exact(n+x))){tuple.push(n);if(!others.some(x=>exact(n+x)))windows.push(n);}}
 for(const p of primes.filter(p=>p<=19)){const b=mask(p),A=[];for(const r of R)for(let k=0;k<p;k++)if(!b[(r+M*k)%p])A.push(r+M*k);R=A;M*=p;}
 const P=primes.filter(p=>p>19),B=P.map(mask);
 let checked=0;
 for(let v=0;v<=limit-H.at(-1);v+=M)for(const r of R){
  const n=v+r;if(n<=97||n+H.at(-1)>limit)continue;
  let j=0;for(;j<P.length;j++)if(B[j][n%P[j]])break;
  if(j!==P.length)continue;checked++;check(n);
 }
 return {H,limit,checked,tuple,windows};
}

for(const b of [18,33])for(const w of [
 [1,2,4,6,b,2,4,b,2,1],[1,2,4,b,2,4,6,b,2,1]
])console.log(scanOne(w,100000000000));
```
