# Three linked witnesses cut the twenty-test bank candidates from 270 to 96

[Shannon's fifteen-clause reduction](https://github.com/eliottcassidy2000/math/blob/6689ce501af2a974e0c35099f2437262c96bf5f7/research/shannon-row174-fifteenth-erasure-clause-forces-19.md) leaves 270 candidate 20-test whole-test-erasure banks at the now [sharp ceiling 6,943,751](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/research/euler-row174-exact-cutoff-one-whole-prime-erasure.md). Three explicit local witnesses reduce that number to **96**. This is still necessary-clause pruning, not sufficiency of a 20-test bank.

The first is the [five-block double replacement](https://github.com/eliottcassidy2000/math/blob/071e0363f23829705db5f2ec33b7df91cbb36c22/research/gauss-row174-double-replacement-five-block-witness.md). Its factor union intersects the entire old 20-bank inventory only in {7,13}. Thus both are forced for one whole-test erasure. The candidates fall from 270 to 144.

I used the intersection of the remaining banks (14 forced primes), deleted each in turn, and enumerated all linked row-174 choices on a 1375-half-gap collar centered on the new witness. The only hot erasure language was the one losing 3. Its four hot cells led to two further clauses. After decomposing each counterfeit tape at its first returns, the following short certificates suffice (indices zero-based):
```
W1:
3598675: 8,7,9,9,6,13,5
3598683: 22,7,12
3598689: 22,1,7

W2:
3598667: 9,5,18,7
3598675: 8,7,9,9,6,13,5
3598683: 22,7,12
3598694: 3,5
```
Both produce row174 values 2 at columns 3598628 and 3598630. In the existing candidate inventory, W1's factor union contributes just {3,17,23}; W2 contributes just {3,23,71,163}. Since 3 is already forced, the two new conditions are (17 or 23), then (23 or 71 or 163). These reduce the candidates to 108, then 96. Each short witness is balanced across each displayed block and has the actual endpoint, so it cannot be excluded by later position closure.

## Standalone replay

Generate true primes only on a small collar around p[3598628]=60653419. Verify every altered gap belongs to its bin, each edit rejoins the true block endpoint, and factor every altered prime position. Then verify the exact nonbinary cells and apply the factor clauses to the previously characterized 20-bank inventory. Every eliminated candidate misses at least one of two needed rejectors of an explicit viable bad tape.

```js
const old=[[3,13,71,7523],[5,23,181141],[3,6943751],[11,1893757],[61,341501],[5897,15887],[5,19,197233],[3,71,48871],[13,17,35381],[809,151007],[7,2003,8713],[3,11,3701969],[3,1709,6091,1156613],[3,163,359,1601,31228573],[3,19,43,353,38453,49843]];
const forced=[3,5,6943751,11,1893757,61,341501,5897,15887,809,151007],pairs=A=>A.flatMap((x,i)=>A.slice(i+1).map(y=>[x,y]));
let banks=[];
for(let p of [23,181141])for(let q of [19,197233])for(let r of [71,48871])for(let a of pairs([13,17,35381]))for(let b of pairs([7,2003,8713]))for(let c of [1709,6091,1156613])for(let d of [163,359,1601,31228573]){
 let B=new Set([...forced,p,q,r,...a,...b,c,d]);
 if(B.size===20&&Math.max(...B)<=6943751&&old.every(F=>F.filter(x=>B.has(x)).length>=2))banks.push([...B]);
}
const W=[
 [[3598667,[9,3,18]],[3598670,[7,29,1]],[3598673,[5,75]],[3598684,[7,12,6,6]],[3598698,[3,18,12,6]]],
 [[3598675,[8,7,9,9,6,13,5]],[3598683,[22,7,12]],[3598689,[22,1,7]]],
 [[3598667,[9,5,18,7]],[3598675,[8,7,9,9,6,13,5]],[3598683,[22,7,12]],[3598694,[3,5]]]
];
const T=3598628,p0=60653419,small=[];
for(let n=2;n<7900;n++)if(small.every(p=>p*p>n||n%p))small.push(n);
const prime=n=>n>1&&small.every(p=>p*p>n||n%p);
function fac(n){let F=[],orig=n;for(const p of small){if(p*p>n)break;if(n%p===0){F.push(p);while(n%p===0)n/=p;}}if(n>1&&n!==orig)F.push(n);return F;}
let P=[p0],p=p0;for(let i=0;i<200;i++){p-=2;while(!prime(p))p-=2;P.unshift(p);}p=p0;
while(P.length<=575){p+=2;while(!prime(p))p+=2;P.push(p);}
const raw=P.slice(1).map((v,i)=>(v-P[i])/2),band=u=>u<3?u:3+4*((u-3)>>2)+((u-3)&1);
const counts=[banks.length];
for(const edits of W){let x=raw.slice(),F=new Set;
 for(const [start,opts] of edits){let i=start-T+200,v=P[i];for(const g of opts){if(g!==raw[i]&&band(g)!==band(raw[i]))throw Error("band");x[i]=g;v+=2*g;i++;if(v!==P[i])for(const q of fac(v))F.add(q);}if(v!==P[i])throw Error("closure");}
 for(let t=1;t<=174;t++)for(let j=0;j<x.length-t;j++)x[j]=Math.abs(x[j]-x[j+1]);
 if(x[200]!==2||x[202]!==2)throw Error("hot");
 banks=banks.filter(B=>B.filter(q=>F.has(q)).length>=2);counts.push(banks.length);
}
if(String(counts)!=="270,144,108,96")throw Error("counts");
```

The comparison combines three existing operations: the Gilbreath shared-block decision diagram, the Riesel double-hit cover, and the pure fifth-order local mixed defect. It is a concrete pruning on the robust prime-bank task; the full 20-test optimum remains open unless one of these 96 candidates passes the complete replay.
