# Counting row zero: a shift-six pair first goes hot at depth twelve

The [shift-three initial-row obstruction](https://github.com/eliottcassidy2000/math/blob/2752d7e72c2997373bef05ce515263afdf9bd6ad/research/gilbreath-shift-three-depth-six-real-prime-minimum-and-initial-row-obstruction.md) rules out deep overlapping pairs when row zero must be cold. This does not extrapolate to larger shifts. Require both marked left-wall columns to start at half-gap 1, remain binary through depth d−1, then exceed 1 at depth d. Allow ordinary gaps at most 14, at most two above 8, and start above 3. A word of length s+d+1 uses the two left-wall marks 0 and s.

## Exact admissible table in shifts 4 through 8 and depths 3 through 16

Every nonempty entry is listed. Word order matters; the two left boundaries distinguish reversal.

| Shift | Depth | Admissible words | Minimum ordinary span |
|---:|---:|---:|---:|
| 4 | 3 | 3 | 42 |
| 4 | 4 | 1 | 56 |
| 5 | 3 | 2 | 54 |
| 5 | 5 | 2 | 62 |
| 6 | 3 | 3 | 56 |
| 6 | 4 | 1 | 62 |
| 6 | 5 | 2 | 62 |
| 6 | 12 | 4 | 108 |
| 7 | 3 | 2 | 56 |

Here admissibility means there is no fixed prime divisor of the marked offsets: check only primes at most the number of marked sites. The marked residue condition is monotone under extending the word, and each newly computed right diagonal closes a previously untested constraint from a marked column. Those properties prove completeness of the pruning checks below. No all-depth cutoff follows from this table.

## The two types of depth-twelve witness

A minimum-span word is
```
1 2 3 4 3 5 1 2 3 4 3 2 1 2 3 4 3 2 6.
```
The marks read `1,1,0,0,0,1,0,1,0,0,0,0,2` and `1,1,0,0,0,0,0,0,0,0,0,0,3`. Another span-108 word gives the same traces. The two span-110 words have terminal heights 2 and 4. None of the four is realized on primes through 10^12: a wheel through 37 leaves 90,257 total candidate word/start pairs above 37, and every one has a required value failing the base-2 strong probable-prime congruence. The use of base 2 is one-sided: rejection proves composite, and no acceptance is used to certify primality. Starts through 37 are checked directly. These words do have admissible consecutive-prime progressions conditionally: give each omitted offset its own distinct guard prime above the span and apply the prime-tuples conjecture as in the [bounded-cone census](https://github.com/eliottcassidy2000/math/blob/6b3990bbbd7eaa268f47111192b43901e2465fec/research/fermat-gilbreath-billion-bounded-cone-and-translated-first-hit-census.md).

There is an actual minimizing shift-four depth-three witness: at 77,237 the half-gap word is (1,2,3,6,1,2,1,5). Trial division checks every integer in the span, including all interlopers. This is a translated cone, not the wall anchored at prime 2.

## Replay (JavaScript)

```js
const assert=x=>{if(!x)throw Error("audit")};
const small=[2,3,5,7,11,13,17,19,23,29,31,37];
function words(s,d){
 const n=s+d+1,W=[],a=[],H=[0],P=small.filter(p=>p<=n+1);
 function go(j,l,row){
  if(j===n){W.push([a.slice(),H.slice()]);return;}
  for(let g=1;g<=((j===0||j===s)?1:7);g++){
   if(g>4&&l===2)break;
   const y=H.at(-1)+2*g;
   if(P.some(p=>H.length>=p-1&&new Set([...H.map(x=>x%p),y%p]).size===p))continue;
   const rr=[g];let bad=false;
   for(let k=1;k<=j;k++){const h=Math.abs(row[k-1]-rr[k-1]),i=j-k;rr.push(h);
    if((i===0||i===s)&&k<=d&&((k===d)!==(h>1))){bad=true;break;}}
   if(bad)continue;
   a.push(g);H.push(y);go(j+1,l+(g>4),rr);H.pop();a.pop();
  }
 }
 go(0,0,[]);return W;
}
function wall(a){let r=[];while(a.length){r.push(a[0]);a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return r;}
const table=[];
for(let s=4;s<=8;s++)for(let d=3;d<=16;d++){
 const W=words(s,d);if(W.length)table.push([s,d,W.length,Math.min(...W.map(([,h])=>h.at(-1)))]);
}
assert(String(table)===String([[4,3,3,42],[4,4,1,56],[5,3,2,54],[5,5,2,62],[6,3,3,56],[6,4,1,62],[6,5,2,62],[6,12,4,108],[7,3,2,56]]));
function base2(n){
 const N=BigInt(n);let d=N-1n,s=0;
 while((d&1n)===0n){d>>=1n;s++;}
 let x=1n,a=2n;while(d){if(d&1n)x=x*a%N;a=a*a%N;d>>=1n;}
 if(x===1n||x===N-1n)return true;
 for(let k=1;k<s;k++){x=x*x%N;if(x===N-1n)return true;}return false;
}
const counts=[];
for(const [w,H] of words(6,12)){
 let A=[0],M=1;
 for(const p of small){
  const bad=new Set(H.map(x=>(p-x%p)%p)),B=[];
  for(const x of A)for(let i=0;i<p;i++){
   const y=x+i*M;if(y<=1e12-H.at(-1)&&!bad.has(y%p))B.push(y);
  }
  M*=p;A=B;
 }
 const other=A.filter(x=>H.every(h=>base2(x+h)));
 counts.push([H.at(-1),A.length,other.length,wall(w.slice(0,13)).at(-1),wall(w.slice(6)).at(-1)]);
}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const [realWord,realH]=words(4,3).find(([,h])=>h.at(-1)===42);
for(let h=0;h<=42;h++)assert(prime(77237+h)===realH.includes(h));
assert(String(counts)==="108,16650,0,2,3,110,22069,0,2,4,108,22133,0,2,3,110,29405,0,2,4");
for(const [,H] of words(6,12)) for(let x=2;x<=37;x++)assert(!H.every(h=>prime(x+h)));
console.log({counts,table,realWord,realH});
```
