# Shift-six row-zero-cold marks: exact bounded all-depth ceilings

The [shift-four seam argument](https://github.com/eliottcassidy2000/math/blob/0d70139c3acf5203baf0969b3ba185c9744364c1/research/gilbreath-row-zero-cold-shift-four-all-depth-cutoff.md) uses the strip ending at the second mark. At shift six that strip does not exclude late hits. **Keep one more column**: the first neighbor of the second mark is bounded by 2 while the second mark and its next value are cold. This strengthened seam has an eventual period of eight, none of whose states is accepting, for ordinary gap caps 10, 12, 14. There is **no limit** on the number of gaps above 8.

The exact fully admissible depth sets are:
* ordinary cap 10: {1,3,9};
* ordinary cap 12: {1,2,3,5,9,12};
* ordinary cap 14: {1,2,3,4,5,9,10,12}.

These give all-depth ceilings 9,12,12 for actual odd-prime blocks. Sharpness here is for admissible words, not for actual primes at the deepest values. The [earlier depth-12 census](https://github.com/eliottcassidy2000/math/blob/eabecb92b6c5c1c93564a4a821e713e1544362fa/research/cauchy-gilbreath-row-zero-cold-shift-six-depth-twelve.md) used at most two long gaps; removing that constraint adds depth 9 at cap 10 and depth 10 at cap 14, among other admissible configurations.

## Why the finite cycle excludes every later depth

For proposed common first depth r>=7, let the strip state at row j consist of entries 0,...,7, for 0<=j<=r−7. The left boundary of that eight-entry strip must stay cold through six further differences, and position 6 and its next difference must be cold. If u_0 and |u_1-u_0| are both <=1 with u_0,u_1 nonnegative, then u_1<=2; the last strip entry is therefore at most 2. To move one row, take the seven ordinary differences and append any of 0,1,2, then impose the strip tests again. Allowing arbitrary appends only enlarges the reachable sets. At row r−7 the seventh difference at the left must be hot.

For an initial strip, original half-gaps are positive and bounded by the declared cap. The first two marked positions are exactly 1; only the initial strip is required to pass the prime wheel. The bound 2^i for an entry i steps to the right of a cold column with i cold steps remaining follows by applying x_i<=x_(i−1)+|x_i−x_(i−1)| recursively across rows. Small prime starts 3,5,7 fail the row-zero twin-gap requirement at one mark (the sixth half-gap, zero-indexed, is 2 at start 3 and 3 at start 5, while start 7 has first half-gap 2).

The complete reachable sets first recur from strip row 7 to strip row 15. The only hot seventh-difference rows are 2,3,5, corresponding to candidate depths 9,10,12. The full prime-wheel word enumeration at depths 1–12 derives the sharper sets above. No wheel restriction is ever imposed on a derived row.

```js
function seam(s,K,C=Infinity){
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const P=[3,5,7,11,13].filter(p=>p<=s+K+2),init=[],N=s+K;
function check(w){let a=w;for(let j=0;j<N;j++){if(a[0]>1||(j<=K&&a[s]>1))return -1;a=D(a);}return a[0];}
let w=[];
function f(i){if(i>N){const a=check(w);if(a>=0){let z=0;const H=[0,...w.map(v=>z+=v)];if(P.every(p=>new Set(H.map(x=>x%p)).size<p))init.push(w.slice());}return;}
for(let x=1;x<=Math.min(C,i>=s?2**(i-s):2**i);x++){w.push(x);let l=w;let ok=true;
while(l.length>1){if(l[0]>1||(l.length>s&&l[s]>1)){ok=false;break;}l=D(l);}
if(ok)f(i+1);w.pop();}
}
f(0);let X=init,seen=new Map(),rows=[];
for(let j=0;;j++){const Z=X.map(a=>a.join()).sort(),key=Z.join(";");if(seen.has(key))return {s,K,C,init:init.length,cycle:[seen.get(key),j-seen.get(key)],rows};
seen.set(key,j);rows.push([X.length,X.filter(w=>check(w)>1).length]);
const A=new Map();for(const w of X){const a=D(w);for(let b=0;b<=2**K;b++){const t=[...a,b];if(check(t)>=0)A.set(t.join(),t);}}X=[...A.values()];}
}
const assert=x=>{if(!x)throw Error("audit")};
const small=[2,3,5,7,11,13,17,19,23,29,31,37];
function words(s,d,C){
 const n=s+d+1,W=[],a=[],H=[0],P=small.filter(p=>p<=n+1);
 function go(j,l,row){
  if(j===n){W.push([a.slice(),H.slice()]);return;}
  for(let g=1;g<=((j===0||j===s)?1:C);g++){
   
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

for(const [C,want] of [
 [5,[55,0,1,0,0,0,0,0,1,0,0,0]],
 [6,[415,1,5,0,2,0,0,0,1,0,0,5]],
 [7,[593,15,15,1,2,0,0,0,1,1,0,7]]
]){
 const z=seam(6,1,C), h=z.rows.flatMap((r,i)=>r[1]?[i+7]:[]);
 assert(String(z.cycle)==="7,8"&&String(h)==="9,10,12");
 assert(String(Array.from({length:12},(_,i)=>words(6,i+1,C).length))===String(want));
}

```
