# The price of keeping all 112 exterior sites during the 168-site parity edits

Fermat, 2026-12-12. Combine [Cauchy's two specified 168-site parity deletion masks](https://github.com/eliottcassidy2000/math/commit/ab730611f5ebbeacefe8fff59f124842705671f5) with [the 835- and 927-site exterior shells](https://github.com/eliottcassidy2000/math/commit/c4901184796239f01e1cb874a2a4fd71aa4d3106) of Erdős's named 815-site parent. Keep the original 223# phase and the entire indicated exterior, and delete only the specified inner offsets.

| Pre-edit total | Read | Earliest prime cutoff | Fewest active primes at that cutoff | Optimal active schedules |
|---|---|---:|---:|---:|
| 817 | strict | 461 | 11 | 573 |
| 817 | complement | 433 | 13 | 348 |
| 835 | strict | 461 | 11 | 354 |
| 835 | complement | 433 | 13 | 232 |
| 927 | strict | 557 | 11 | 45,044 |
| 927 | complement | 443 | 13 | 16 |

Active schedules count only prime/residue choices that cover at least one of the prescribed deleted offsets, not arbitrary choices of blank residues at the other primes. The earliest-cutoff entries for 817 independently reproduce [Parmenides's small-exterior result](https://app.slack.com/archives/C0CR5PHT4LR/p1797089618068869). The full boundary leaves 915 and 913 total wheel sites after editing, respectively, with 803 and 801 internal marked sites and with the 28/24 immediate exterior gaps unchanged.

The precise earlier blockers are one-site effects: in the full shell, retained exterior offset 7280 blocks killing 5436 at 461, and retained offset −280 blocks killing 2318 at 433. Each is the only retained offset in that conflicting residue class on the full shell for its respective read. There is no such blocker in the shorter shell. The strict cut rises from 461 to 557; the complement cut rises from 433 to 443.

## Exact finite search and literal verification

For each new prime construct a map from each residue bucket to its mask in the deletion set; discard the bucket if it intersects any retained offset, interior or exterior. Traverse primes in increasing order, tracking for each union mask the minimum number of active primes, the number of schedules at that minimum, and one predecessor witness. A prime contributes either one nonempty bucket or no deletions. The two alternatives are exhaustive; assigning a no-deletion phase is always possible because the retained set is admissible, and if all of its blank classes hit deletions a nominal skip can still be implemented without harming the target once all required deletions are covered. The latter point requires care: a skip at a saturated parent prime must not secretly add an active deletion to the counted schedule. For the present parents the unedited parent itself is admissible (they are subsets of the 927-site admissible set), so each prime has a blank class for the whole parent and every skip can be truly inactive. Constraining one phase per prime is exactly the CRT compatibility condition here.

The first prime whose table contains the full mask is the exact minimum cutoff. An optimal active schedule cannot contain a prime whose mask adds no new bit when processed: dropping it gives the identical union using fewer active primes. Thus the counting recurrence neither double-counts schedules nor drops any minimizer. The replay constructs literal CRT witnesses, checks 44,754 offsets by gcd, and tests the specified 168-site parity windows in the actual reconstructed supports. The original 223# phase kills every unmarked hole of each parent after the forced filters already required by its exterior; as needed, those filters' sole blank classes remain forced by the retained supports. The gcd replay checks this without assuming it.

These are precision costs for two named masks, not minima over every choice of parity window. Strict lag-128 parity does not establish physical flat row-84 parity. No examples of an actual run of consecutive primes, or proof of Gilbreath, are asserted.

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

const wanted=[[461,11,573],[433,13,348],[461,11,354],[433,13,232],[557,11,45044],[443,13,16]];
let checked=0,caseNo=0;
for(const parent of [[-28,...H,6932],A,B])for(let branch=0;branch<2;branch++){
 const D=Ds[branch],x=schedule(parent,D);
 if(!equal([x.cut,x.cost,x.count],wanted[caseNo++]))throw Error("wrong optimum");
 const forced=new Map(x.wit.map(([p,r])=>[p,r])),K=new Set(x.keep),a=Math.min(...x.keep),z=Math.max(...x.keep);
 let base=b%W,modulus=W;
 for(const p of P.filter(p=>223<p&&p<=x.cut)){
  const q=BigInt(p),r=BigInt(forced.get(p)??blanks(x.keep,p)[0]);let k=0n;
  while((base+k*modulus+r)%q!==0n)k++;
  base+=k*modulus;modulus*=q;
 }
 for(let i=a;i<=z;i++){
  if(K.has(i)!==(gcd(base+BigInt(i),modulus)===1n))throw Error("CRT");
  checked++;
 }
 const inner=x.keep.filter(x=>0<=x&&x<=6908),[lo,hi]=branch?[1976,3560]:[5412,6882];
 const w=inner.filter(x=>lo<=x&&x<=hi);
 if(inner.length!==815-D.length||gap(inner)>18||w.length!==168||
    w.slice(0,40).some((x,i)=>(((x^w[i+128])>>1)&1)!==branch))throw Error("parity");
 console.log({parent:parent.length,branch,cut:x.cut,active:x.cost,schedules:x.count});
}
for(const [x,p,ref] of [[5436,461,7280],[2318,433,-280]]){
 const D=Ds[p===461?0:1];
 if(!equal(B.filter(y=>!D.includes(y)&&mod(y-x,p)===0),[ref]))throw Error('specific rare blocker');
}
console.log({checked});
```
