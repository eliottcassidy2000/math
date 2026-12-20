# Cap-nine odd half gaps: a sharp admissible four-level reduction

The five full gaps are {2,6,10,14,18}. [Their cap-seven subalphabet reaches the two values 0 and 4 after four steps](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md). [The larger alphabet still produces 8 at depth eight](https://github.com/eliottcassidy2000/math/blob/ee4146fc2468058ac7944bf73e83177902365d0d/research/riemann-gilbreath-odd-cap-nine-integer-rule90-break.md). The exact first two all-height reductions for the larger alphabet are:

- At depth **4**, the value **16** is gone.
- At depth **32**, the value **12** is gone. The allowed values from then on are contained in **{0,4,8}**. This does not assert that 8 eventually disappears.

The second bound is sharp among admissible words: there are 36 oriented witnesses producing 12 at depth 31. In the normalized alphabet 0,1,2,3,4 (full gap 2+4v), one witness is `02410423424344234423442342414044`. It is not asserted to occur on consecutive primes. In a scan through starts 50 million, the deepest occurrences of the values 4,8,12,16 were depths 13,8,6,3, respectively. The depth-six 12 occurs at start 1,393,069.

## Local proof

One absolute difference rescales the normalized differences by 4, and subsequent updates keep that factor. A maximal value at a parent needs a child of the same value: |a−b|=M with 0≤a,b≤M means {a,b}={0,M}. Thus every word with a maximal apex is produced by appending to, or prepending before, a shorter word with that maximal apex. Testing the two children requires no information about any later row.

Start the height-four branch at depth one and grow both ends until there are no successors; the counts are 2,2,4,0. Only moduli through 5 can matter at the final width. No row can later increase its maximum, so at depth four switch to height three. Exhaust the 5⁵ words of width five for its seed, then again grow both ends from a height-three parent. In each step retain the word only if its translated mark offsets miss at least one residue at each tested prime. Primes through 11 alone suffice to give an empty catalog at depth 32. Testing all primes through 31 leaves the same 36 depth-31 witnesses, so the admissible sharpness claim checks all primes (these words have only 33 marks). For starts at most 31 use the small-start part of the direct prime sieve; any counterexample at depths 4 or 32 would end by 31+33·18. The remaining starts exceed the primes used in the sieve, so no small-prime exception is possible.

## Exact replay

```js
const four=(()=>{
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73], hist=[];
const admiss=s=>{let d=0,a=[0];for(const c of s){d+=1+2*Number(c);a.push(d);}return P.every(p=>p>a.length||new Set(a.map(x=>x%p)).size<p);};
const hot=s=>{const v=[...s].map(Number);for(let j=v.length-1;j>0;j--)for(let i=0;i<j;i++)v[i]=Math.abs(v[i+1]-v[i]);return v[0]===4;};
let S=new Set(["04","40"].filter(admiss));
while(S.size&&hist.length<10){
 hist.push([S.values().next().value.length-1,S.size,S.values().next().value]);let N=new Set;
 for(const s of S)for(let i=0;i<=4;i++)for(const w of [s+i,i+s])if(!N.has(w)&&hot(w)&&admiss(w))N.add(w);
 S=N;
 if(S.size>150000){hist.push(["aborted",S.size]);break;}
}
return hist;
})();
const three=(()=>{
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73], hist=[];
const admiss=s=>{let d=0,a=[0];for(const c of s){d+=1+2*Number(c);a.push(d);}return P.every(p=>p>a.length||new Set(a.map(x=>x%p)).size<p);};
const hot=s=>{const v=[...s].map(Number);for(let j=v.length-1;j>0;j--)for(let i=0;i<j;i++)v[i]=Math.abs(v[i+1]-v[i]);return v[0]===3;};
let S=new Set;for(let i=0;i<3125;i++){const w=i.toString(5).padStart(5,"0");if(hot(w)&&admiss(w))S.add(w);}
while(S.size&&hist.length<70){
 hist.push([S.values().next().value.length-1,S.size,S.values().next().value]);let N=new Set;
 for(const s of S)for(let i=0;i<=4;i++)for(const w of [s+i,i+s])if(!N.has(w)&&hot(w)&&admiss(w))N.add(w);
 S=N;
 if(S.size>150000){hist.push(["aborted",S.size]);break;}
}
return hist;
})();
const eleven=(()=>{
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73], hist=[];
const admiss=s=>{let d=0,a=[0];for(const c of s){d+=1+2*Number(c);a.push(d);}return P.every(p=>p>11||p>a.length||new Set(a.map(x=>x%p)).size<p);};
const hot=s=>{const v=[...s].map(Number);for(let j=v.length-1;j>0;j--)for(let i=0;i<j;i++)v[i]=Math.abs(v[i+1]-v[i]);return v[0]===3;};
let S=new Set;for(let i=0;i<3125;i++){const w=i.toString(5).padStart(5,"0");if(hot(w)&&admiss(w))S.add(w);}
while(S.size&&hist.length<70){
 hist.push([S.values().next().value.length-1,S.size,S.values().next().value]);let N=new Set;
 for(const s of S)for(let i=0;i<=4;i++)for(const w of [s+i,i+s])if(!N.has(w)&&hot(w)&&admiss(w))N.add(w);
 S=N;
 if(S.size>150000){hist.push(["aborted",S.size]);break;}
}
return hist;
})();
const actual=(()=>{
const N=50000000,B=N+1000,C=new Uint8Array(B+1);for(let p=2;p*p<=B;p++)if(!C[p])for(let j=p*p;j<=B;j+=p)C[j]=1;
let last=3, ps=[3],row=[],best=[-1,-1,-1,-1,-1],wit=[];
for(let p=5;p<=B;p+=2)if(!C[p]){const g=p-last;
 if(g%4!==2||g>18){row=[];ps=[p];last=p;continue;}
 let z=(g-2)/4;ps.push(p);for(let d=0;d<=row.length;d++){let old=row[d];row[d]=z;if(d>best[z]&&ps[ps.length-d-2]<=N){best[z]=d;wit[z]=ps.slice(-d-2);}if(old===undefined)break;z=Math.abs(z-old);}
 last=p;
}return {best,wit};
})();
if(four.map(r=>r[1]).join(",")!=="2,2,4"||three.at(-1)[0]!==31||three.at(-1)[1]!==36||JSON.stringify(three)!==JSON.stringify(eleven)||actual.best.join(",")!=="13,13,8,6,3")throw Error("census");
```
