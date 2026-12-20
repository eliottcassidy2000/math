# Exact spacer frontiers for positive cap-nine depth-two cells

The [sharp zero-free caps](https://github.com/eliottcassidy2000/abstract-structures/blob/2619510b500b62e7ba27eac1cf266711d4d160e2/abstract-concepts/gilbreath-positive-depth-two-cap-nine-sharp-wheel.md) are 16,16,3 according to the first-difference residue r. The [zero-inclusive ceiling](https://github.com/eliottcassidy2000/abstract-structures/blob/c7ddc0f7318885c39a08446762a66f9b465a068f/abstract-concepts/gilbreath-cap-nine-125-admissible-extremizer.md) is 125. Here is the bridge: the exact minimum number of zeros required to fit s positive multiples of 3 within one divisible depth-two run, using all-prime-admissible sites and cap-nine half-gaps.

| residue r | scores s | minimum zeros, in score order |
|---|---|---|
| 0 | 1–16 | 0 throughout |
| 0 | 17–32 | 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 4 |
| 1 | 1–16 | 0 throughout |
| 1 | 17–32 | 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 4, 4, 4, 4, 5 |
| 2 | 1–3 | 0 throughout |
| 2 | 4–18 | 1, 1, 1, 2, 2, 3, 3, 5, 6, 7, 8, 9, 12, 13, 17 |

At 26 positives residue zero still needs only one spacer; residue one already needs three. At 32 the minima are four and five. Residue two needs seventeen zeros for eighteen positives. Add s+3 to obtain the minimum number of prime sites. For comparison with a smaller cap, see the [cap-five/six minimum-spacer frontier](https://github.com/eliottcassidy2000/math/blob/cd9c44ddb22d88ffe3d2a989d7ba385b73161a1a/research/cauchy-gilbreath-depth-two-positive-packing-minimum-spacers.md).

## Actual windows through 50 million

Allowing internal zeros raises the observed positive score from seven (the contiguous record) to **nine**. In residue one, the interval 12,370,597–12,370,717 gives depth-two row (3,3,6,3,0,3,6,0,3,3,3). All nine positives lie in a single divisible run. Its prefix ending 12,370,703 gives eight. For residue zero the observed maximum is six and for residue two it is four. The shortest observed site counts at scores 1,…,maximum are:
```
0: 4, 5, 6, 7, 8, 9
1: 4, 5, 6, 7, 8, 9, 10, 13, 14
2: 4, 5, 6, 8
```
Every displayed shortest observation was independently trial-divided across its entire interval. The observed nine is not claimed maximal without a bound on prime size. For residue one, the eight and nine records each use two more zeros than the corresponding admissible minimum. These are all interior windows.

## Exact frontier replay

A zero divides the positive cells into consecutive runs, so z≥floor((s−1)/L_r), where L_r is the zero-free cap above. For every smaller candidate budget not excluded by this inequality, use depth-first search on site offsets. On appending a gap, retain its exact difference from the last, require residue r, and charge a zero or a positive cell by equality of successive differences. Prune a prefix only if budget is exceeded or if its sites fill all residues of some prime at most s+z+3. Larger primes cannot be filled by the whole candidate; the prime 2 is automatically omitted by the even actual offsets. This is a complete exclusion, not a search over a restricted start range. Every tested budget completed below the supplied safety cutoff.

```javascript
const search = (r,s,Z,lim)=>{let finish=null,n=0;const p=[3,5,7,11,13,17,19,23,29,31,37,41].filter(v=>v<=s+Z+3),m=p.map(x=>(1n<<BigInt(x))-1n);const bit=p.map(q=>Array.from({length:q},(_,i)=>1n<<BigInt(i)));function go(a,x,g,d,z,sc,ms){n++;if(n>lim)return;if(sc===s){finish=a.slice();return}if(a.length>=s+Z+2)return;for(let h=1;h<=9&&!finish;h++){let f=Math.abs(h-g),same=a.length>1&&f===d;if(a.length&&f%3!==r||same&&z>=Z)continue;let y=x+h,b=p.map((p,i)=>ms[i]|bit[i][y%p]);if(b.some((x,i)=>x===m[i]))continue;a.push(h);go(a,y,h,f,z+(same?1:0),sc+(a.length>=3&&!same?1:0),b);a.pop()}}go([],0,0,0,0,0,p.map(()=>1n));return {finish,n}};
const zeroFree = [[6,3,9,6,6,9,9,3,3,6,6,9,9,6,6,9,3,6],[9,2,1,5,4,8,1,5,4,8,7,3,2,6,7,3,2,9],[3,1,6,8,3]];
const entries = [[0,18,1,[3,3,6,6,9,3,3,9,6,3,9,6,6,9,9,3,3,6,6,9,9]],[0,19,1,[3,3,6,6,9,3,3,9,6,3,9,6,6,9,9,3,3,6,6,9,9,6]],[0,20,1,[3,3,6,6,9,3,3,9,9,9,6,6,9,9,3,3,6,6,9,9,6,6,9]],[0,21,1,[3,3,6,6,9,3,3,9,9,9,6,6,9,9,3,3,6,6,9,9,6,6,9,9]],[0,22,1,[3,6,6,3,3,9,9,6,6,9,3,6,9,3,3,9,6,6,3,3,9,9,6,6,3]],[0,23,1,[3,6,6,9,9,3,3,6,6,9,3,3,9,6,3,9,6,6,9,9,3,3,6,6,9,9]],[0,24,1,[3,6,6,9,9,3,3,6,6,9,3,3,9,6,3,9,6,6,9,9,3,3,6,6,9,9,6]],[0,25,1,[3,6,6,9,9,3,3,6,6,9,3,3,9,9,9,6,6,9,9,3,3,6,6,9,9,6,6,9]],[0,26,1,[3,6,6,9,9,3,3,6,6,9,3,3,9,9,9,6,6,9,9,3,3,6,6,9,9,6,6,9,9]],[0,27,2,[3,3,9,6,6,3,3,9,3,3,9,9,6,6,9,3,6,9,3,3,9,6,6,3,3,9,9,6,6,3,9]],[0,28,2,[3,3,9,9,9,6,6,9,9,3,3,6,6,9,9,6,6,9,9,9,3,3,9,6,6,3,3,9,9,6,6,3]],[0,29,2,[3,6,6,9,9,3,3,6,6,9,3,3,9,9,9,6,6,9,9,3,3,6,6,9,9,6,6,9,9,9,3,3,6]],[0,30,3,[3,3,9,9,9,3,3,9,6,6,3,3,3,6,6,9,9,6,6,9,3,6,9,3,3,9,6,6,3,3,9,9,6,6,3]],[0,31,3,[3,3,9,9,9,3,3,9,6,6,3,3,9,3,3,9,9,6,6,9,3,6,9,3,3,9,6,6,3,3,9,9,6,6,3,9]],[0,32,4,[3,3,9,6,6,9,9,3,3,9,6,6,9,6,6,9,3,3,3,9,6,6,9,6,6,9,9,6,6,9,3,3,9,9,9,3,3,9]],[1,18,1,[1,5,4,8,1,5,4,8,7,3,2,6,7,3,2,3,7,8,1,5,4]],[1,19,1,[2,1,5,4,8,1,5,4,8,7,3,2,6,7,3,2,3,7,8,1,5,4]],[1,20,1,[4,5,1,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,5,1,2,9]],[1,21,2,[1,5,4,8,1,5,1,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,5,1]],[1,22,2,[1,5,4,8,1,5,1,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,5,1,2]],[1,23,2,[1,5,4,8,1,5,1,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,5,1,2,9]],[1,24,2,[2,1,5,4,8,1,5,1,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,5,1,2,9]],[1,25,3,[1,5,4,8,7,3,2,6,7,3,2,3,7,6,2,3,7,8,1,5,1,8,7,3,2,3,7,8,1,5]],[1,26,3,[1,5,4,8,7,3,2,6,7,3,2,3,7,6,2,3,7,8,1,5,1,8,7,3,2,3,7,8,1,5,6]],[1,27,3,[7,6,2,3,7,8,1,5,4,5,1,8,7,3,2,6,7,8,4,8,1,5,4,8,7,3,2,6,7,3,2,9]],[1,28,4,[1,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,8,7,6,2,3,7,8,1,5,4,5,1,8,7,3,2,6]],[1,29,4,[1,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,8,7,6,2,3,7,8,1,5,4,5,1,8,7,3,2,6,7]],[1,30,4,[3,4,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,8,7,6,2,3,7,8,1,5,4,5,1,8,7,3,2,6,7]],[1,31,4,[4,5,1,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,8,7,6,2,3,7,8,1,5,4,5,1,8,7,3,2,6,7]],[2,4,1,[1,3,8,3,1,6,8]],[2,5,1,[3,1,6,8,6,1,3,8]],[2,6,1,[8,6,1,3,8,3,1,6,8]],[2,7,2,[1,6,8,6,1,3,8,3,1,6,8]],[2,8,2,[3,1,6,8,6,1,3,8,3,1,6,8]],[2,9,3,[1,6,8,6,1,3,8,3,1,6,8,6,1,3]],[2,10,3,[3,1,6,8,6,1,3,8,3,1,6,8,6,1,3]],[2,11,5,[2,7,5,3,1,6,8,6,1,3,8,3,1,6,8,6,1,3]],[2,12,6,[5,7,2,7,5,3,1,6,8,6,1,3,8,3,1,6,8,6,1,9]],[2,13,7,[3,1,6,8,6,1,3,8,3,1,6,8,6,1,3,5,7,5,7,2,4,9]],[2,14,8,[3,1,6,8,6,1,3,8,3,1,6,8,6,1,3,5,7,5,7,2,4,2,7,5]],[2,15,9,[3,1,6,8,6,1,3,8,3,1,6,8,6,1,3,5,7,5,7,2,4,2,7,2,4,9]],[2,16,12,[5,7,2,4,2,7,2,4,6,8,6,1,3,8,3,1,6,8,6,1,3,5,7,5,7,2,4,2,7,5]],[2,17,13,[5,7,2,4,2,7,2,4,6,8,6,1,3,8,3,1,6,8,6,1,3,5,7,5,7,2,4,2,7,2,4,9]],[2,18,17,[6,1,3,5,7,5,7,2,4,2,7,2,4,6,8,6,1,3,8,3,1,6,8,6,1,3,5,7,5,7,2,4,2,7,2,4,9]],[1,32,5,[1,8,7,3,2,3,7,6,2,3,7,8,4,5,1,8,4,8,7,6,2,3,7,8,1,5,4,5,1,8,7,3,2,6,7,6,2,3,7]],[0,17,1,[3,6,6,9,3,3,9,6,3,9,6,6,9,9,3,3,6,6,9,9]],[1,17,1,[5,4,8,1,5,4,8,7,3,2,6,7,3,2,3,7,8,1,5,4]]];
const L = [16,16,3];
function verify(r,s,Z,g){
 const O=[0];for(const x of g){if(x<1||x>9)throw Error("gap");O.push(O.at(-1)+x)}
 const fold=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 const d=fold(g), b=fold(d);
 if(d.some(v=>v%3!==r)||b.filter(Boolean).length!==s||b.length!==s+Z)throw Error("score");
 for(let p=3;p<=O.length;p+=2){
  let prime=true;for(let t=2;t*t<=p;t++)if(p%t===0)prime=false;
  if(prime&&new Set(O.map(x=>x%p)).size===p)throw Error("inadmissible");
 }
}
for(let r=0;r<3;r++)verify(r,L[r],0,zeroFree[r]);
for(const [r,s,Z,g] of entries){
 verify(r,s,Z,g);
 for(let k=Math.floor((s-1)/L[r]);k<Z;k++){
  const v=search(r,s,k,4000000);
  if(v.finish||v.n>4000000)throw Error("lower budget not excluded");
 }
}
```
Shorter positive-only words are contiguous trims of the three zero-free words. Shapes are not claimed realized by primes at the larger scores. The actual short-run census uses this separate sieve (last run cells are indexed by their final prime):
```javascript
const observed = N=>{const comp=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!comp[p>>1])for(let j=p*p;j<=N;j+=2*p)comp[j>>1]=1;let q=[[],[],[]],out=[[],[],[]],b=new Uint32Array(512),t=-1,a=-1,f=-1,last=0;
for(let p=3;p<=N;p+=2)if(!comp[p>>1]){t++;b[t%512]=p;const g=(p-last)/2,d=Math.abs(g-a),D=Math.abs(d-f);for(let r=0;r<3;r++){let v=q[r],o=out[r];if(t<3||b[(t-3)%512]<=220||g>9||a>9||b[(t-2)%512]-b[(t-3)%512]>18||D%3||d%3!==r){v.length=0;continue}if(D){v.push(t);for(let s=1;s<=v.length;s++){let j=v[v.length-s]-3,n=t-j+1;if(!o[s-1]||n<o[s-1][0])o[s-1]=[n,b[j%512],p]}}}a=g;f=d;last=p;}return out};
const got=observed(50000000);
if(JSON.stringify(got)!=="[[[4,1493,1523],[5,1889,1931],[6,128413,128467],[7,128413,128473],[8,1077143,1077233],[9,21296707,21296809]],[[4,277,293],[5,619,647],[6,1823,1871],[7,18743,18797],[8,177893,177953],[9,800521,800593],[10,3632701,3632803],[13,12370597,12370703],[14,12370597,12370717]],[[4,283,311],[5,761,797],[6,3853,3907],[8,1040159,1040219]]]")throw Error("sieve replay");
```
