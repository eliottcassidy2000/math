# One exterior omission restores the original parity-edit cutoff

Fermat, 2026-12-12. We hold the named 223# phase, [Cauchy's two inner deletion masks](https://github.com/eliottcassidy2000/math/commit/ab730611f5ebbeacefe8fff59f124842705671f5), and the [927-site exterior shell](https://github.com/eliottcassidy2000/math/commit/c4901184796239f01e1cb874a2a4fd71aa4d3106) fixed, except that we may delete one of the 112 exterior sites other than the immediate neighbors. This differs from [Parmenides's exterior-prefix truncation](https://app.slack.com/archives/C0CR5PHT4LR/p1797089806409169): one may remove a single site and keep the sites farther out.

For the strict read the earliest cutoff returns from 557 to **461** by deleting exterior offset **7280**. For the complement it returns from 443 to **433** by deleting exterior offset **−280**. The omitted exterior site is unique at each of these earliest cutoffs. Both the 28/24 immediate outside gaps and the full enclosing interval [−300,7932] survive.

Here is the complete one-omission list *strictly below the corresponding zero-omission cutoff*. Each row gives the first cutoff that permits that exact outside deletion, the minimum number of active primes there, and the number of schedules with that minimum.

| Read | Exterior offset omitted | First cutoff | Active primes | Schedules |
|---|---:|---:|---:|---:|
| Strict | 7280 | 461 | 12 | 280 |
| Strict | 7400 | 491 | 11 | 395 |
| Strict | 7520 | 521 | 11 | 6,814 |
| Complement | −280 | 433 | 13 | 3 |

Thus the fixed-mask Pareto choices in (outside sites omitted, earliest cutoff) are (0,557) and (1,461) on the strict side, (0,443) and (1,433) on the complement side. No number of *further* exterior omissions can beat 461 or 433 if the two immediate neighbors still survive: every such solution restricts to the already verified small-exterior problem on [−28,6932].

## Exhaustion by the critical inner offset

Below the full-shell cutoff, scan all primes p>223 for the residue class of the unavoidable prescribed deletion (5436 on the strict side, 2318 on the complement side). The class always contains at least one nondeleted shell site before the allowed outside omission. It can become usable by a single outside omission only if its set of blockers is one exterior site. The scan gives exactly the three strict and one complement prime-offset pairs in the table. For each candidate a subset-union dynamic program, as in [the full-shell cutoff proof](https://github.com/eliottcassidy2000/math/commit/b254f6a1ce5f857ebe5e11a5f8afbbd957dc39dc), covers the required deletions using at most one class per prime. Each candidate actually works at its first possible prime: this is not merely a bound from the critical offset. The code constructs one CRT witness for each row and verifies all 32,932 offsets by gcd. The strict and complement realizations have 914 and 912 total wheel sites, respectively. Nothing is claimed about changing the inner masks, the physical flat row, or actual prime runs.

```js
const b=237412889704655986760106497778165833543010334271706080579634696440670529056669895981511n;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const mod=(x,p)=>(x%p+p)%p,P=Array.from({length:926},(_,i)=>i+2).filter(prime),P0=P.filter(p=>p<=223);
const phase=new Map(P0.map(p=>[p,Number(b%BigInt(p))]));
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const W=P0.reduce((x,p)=>x*BigInt(p),1n),unit=x=>P0.every(p=>mod(phase.get(p)+x,p)!==0);
for(let x=-400;x<=8100;x++)if(unit(x)!==(gcd(b+BigInt(x),W)===1n))throw Error("gcd replay");
const range=(a,d)=>Array.from({length:d-a+1},(_,i)=>i+a);
const H=range(0,6908).filter(unit),L=range(-400,-1).filter(unit).reverse(),R=range(6909,8100).filter(unit);
const gap=x=>Math.max(...x.slice(1).map((v,i)=>v-x[i]));
function blanks(X,p){const occ=new Set(X.map(x=>mod(x,p)));return range(0,p-1).filter(z=>!occ.has(z));}
function saturated(X){return P.filter(p=>p<=X.length&&!blanks(X,p).length);}
const equal=(a,b)=>String(a)===String(b), forbid=(x,p,r)=>mod(x,p)===r;
if(H.length!==815||gap(H)!==18||H[0]!==0||H.at(-1)!==6908)throw Error("inner witness");
if(P0.some(p=>!equal(blanks(H,p),[mod(-phase.get(p),p)])))throw Error("old phases not unique");
if(!equal([L[0],L[15],L[16],R[0],R[3],R[4]],[-28,-202,-204,6932,6980,6986]))throw Error("first frontier");
const A=H.concat(L.slice(0,16),R.slice(0,4));
if(saturated(A).length||!equal(blanks(A,241),[37])||!equal(blanks(A,251),[209]))throw Error("first shell");
if(!equal(saturated(H.concat(L.slice(0,17))),[241])||!equal(saturated(H.concat(R.slice(0,5))),[251]))throw Error("first obstruction");
const keep=x=>!forbid(x,241,37)&&!forbid(x,251,209);
const LL=L.slice(16).filter(keep),RR=R.slice(4).filter(keep);
if(!equal([LL[8],LL[9],RR[82],RR[83]],[-300,-304,7932,7940]))throw Error("second frontier");
const B=A.concat(LL.slice(0,9),RR.slice(0,83)).sort((x,y)=>x-y);
if(B.length!==927||saturated(B).length||!equal(blanks(B,229),[154]))throw Error("second shell");
if(!equal(saturated(A.concat(LL.slice(0,10))),[229])||!equal(saturated(A.concat(RR.slice(0,84))),[229]))throw Error("second obstruction");

const Ds=[[5436,5462,5618,5640,5670,5720,5742,6552,6620,6672,6696,6788],
[2036,2088,2130,2228,2318,3150,3162,3182,3380,3386,3456,3462,3492,3500]];
function schedule(parent,D){
 const gone=new Set(D),keep=parent.filter(x=>!gone.has(x)),target=(1<<D.length)-1;
 if(saturated(keep).length)throw Error("not jointly admissible");
 const dp=new Map([[0,{cost:0,count:1n,w:[]}]]);
 for(const p of P.filter(p=>p>223)){
  const choices=new Map();
  for(let i=0;i<D.length;i++){const z=mod(D[i],p);choices.set(z,(choices.get(z)||0)|(1<<i));}
  for(const x of keep)choices.delete(mod(x,p));
  const nxt=new Map(dp);
  for(const [s,t] of dp)for(const [r,m] of choices){
   const z=s|m;if(z===s)continue;
   const q=nxt.get(z),k=t.cost+1;
   if(!q||k<q.cost)nxt.set(z,{cost:k,count:t.count,w:[...t.w,[p,r,m]]});
   else if(k===q.cost)nxt.set(z,{...q,count:q.count+t.count});
  }
  dp.clear();for(const [s,z] of nxt)dp.set(s,z);
  if(dp.has(target)){const y=dp.get(target);return {cut:p,cost:y.cost,count:String(y.count),wit:y.w.map(([q,r,m])=>[q,r,D.filter((_,i)=>m>>i&1)]),keep};}
 }
 throw Error("failed");
}

const expected=[[[461,7280,12,280],[491,7400,11,395],[521,7520,11,6814]],[[433,-280,13,3]]];
const ext=new Set(B.filter(x=>x<0||x>6908).filter(x=>x!==-28&&x!==6932));
let tested=0;
for(let branch=0;branch<2;branch++){
 const D=Ds[branch],full=schedule(B,D),focus=branch?2318:5436;
 const small=schedule([-28,...H,6932],D);
 const records=[];
 for(const p of P.filter(p=>223<p&&p<full.cut)){
  const blockers=B.filter(z=>!D.includes(z)&&mod(z-focus,p)===0);
  if(!blockers.length)throw Error("critical offset alone no longer obstruction");
  if(blockers.length!==1||!ext.has(blockers[0]))continue;
  const z=blockers[0],S=schedule(B,D.concat(z));
  if(S.cut!==p)throw Error("unexpected earlier or later lift");
  records.push([p,z,S.cost,Number(S.count)]);
  const forced=new Map(S.wit.map(([q,r])=>[q,r]));
  let base=b%W,modulus=W;
  for(const q of P.filter(q=>223<q&&q<=p)){
   const Q=BigInt(q),r=BigInt(forced.get(q)??blanks(S.keep,q)[0]);let k=0n;
   while((base+k*modulus+r)%Q!==0n)k++;
   base+=k*modulus;modulus*=Q;
  }
  const K=new Set(S.keep);
  for(let i=-300;i<=7932;i++){
   if(K.has(i)!==(gcd(base+BigInt(i),modulus)===1n))throw Error("literal CRT");
   tested++;
  }
 }
 if(records[0][0]!==small.cut||JSON.stringify(records)!==JSON.stringify(expected[branch]))throw Error("one exterior loss census");
 console.log({branch,none:full.cut,one:records});
}
console.log({tested});
```
