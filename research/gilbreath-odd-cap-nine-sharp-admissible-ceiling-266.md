# Exact all-height admissible ceiling: 266 odd cap-nine gaps

The [cap-nine wheel through 59](https://github.com/eliottcassidy2000/math/blob/3013661a95c5a5eafe4568f95d94628133c33f28/research/euler-gilbreath-odd-cap-nine-wheel-through-59.md) gave 268 as an upper bound but no globally admissible maximizing word. The sharp **all-height admissible** ceiling for the full-gap alphabet **{2,6,10,14,18} is 266**. The upper bound is already forced by primes through 61. The lower bound is a single explicit path that passes **every** prime, not just through 61 or 101.

The through-61 sweep has exactly two winning tuples:
```
(8,8,6,9,16,16,29,30,27,17,57,41)   start 7599; half-span 1410
(12,15,12,12,25,13,20,20,41,51,30,28)   start 6005; half-span 1410
```
Here the residues are in the half-index chart, primes 17 through 61. Their last residues agree with the [slack transfer](https://github.com/eliottcassidy2000/math/blob/81eb2796f7577986fa611aa8570220a0120b33f1/research/gilbreath-cap-nine-wheel-slack-phase-transfer.md); the full prefix search excludes stronger children from all other parents. There are multiple later plateau phases, so fixing one through-61 word in advance would not be justified. The witness below was read from a phase through 101, but its **independent** admissibility test reconstructs its 267 marks and checks every possible obstructing prime through 267. Any larger prime has more classes than marks. In this witness prime 103 leaves only one missing class.

## Witness in half-gap units

Read each digit as one half-gap, so the full gaps are twice these digits.
```
59795199335735151951575753339375157951531993935339193953339733539195373935157351533375915753313395919957993593733951953393759799513399575937335933933319519515333757359195337579573953997959135337357539391395799515979935375919995399915151959979593397951515315139575379
```

## What this proves about actual consecutive primes

An actual start above 61 already lies on the required wheel wherever its entire block is prime. Small starts ≤61 have at most four such gaps, by a direct scan through 61+267·18. Therefore **266 is an unconditional upper bound on actual consecutive-prime runs** in this alphabet. The witness is admissible but no actual 266-gap occurrence is established.

Under the prime-tuples conjecture there would be infinitely many actual occurrences of this exact word. To see the consecutiveness condition, assign each unmarked odd interior offset its own prime larger than the full span, choose its residue to make that offset composite, and use CRT. None of these guard primes divides any marked location in that residue. The marked linear forms remain admissible: guard primes have all marks coprime and other primes still see the original admissible residue shape since the CRT step is invertible there. Thus the conditional interpretation is an actual consecutive run, not merely a prime subtuple. No such conjecture is used for either numerical bound proved here.

## Exact replay

The 13-wheel cut leaves a window of length 15015 because steps are at most nine in half units and cannot cross nine consecutive blocked sites. At each subsequent prime, deletion of vertices cannot increase a parent longest-path height. Search below all parents that can still tie the incumbent. The witness test is separate and takes only a few thousand operations.

```js
const rows=[];
function onRow(w){rows.push(w);}

const M=15015,cut=4729,G=[1,3,5,7,9],base=[3,5,7,11,13],X=[];
for(let i=0;i<M;i++)if(base.every(p=>(2*(i+cut)+1)%p))X.push(i);
const D=new Int16Array(M),Q=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
const mods=Q.map(p=>Uint8Array.from({length:M},(_,i)=>(i+cut)%p));
function scan(R){
 D.fill(-1);let max=0,end=0;
 outer:for(let i of X){
  for(let j=0;j<R.length;j++)if(mods[j][i]===R[j])continue outer;
  let z=-1;for(let g of G)if(i>=g&&D[i-g]>z)z=D[i-g];
  D[i]=z+1;if(D[i]>max){max=D[i];end=i;}
 }
 return {max,end};
}
const A=[];
for(let a=0;a<17;a++)for(let b=0;b<19;b++)for(let c=0;c<23;c++){
 const R=[a,b,c];A.push({R,...scan(R)});
}
A.sort((a,b)=>b.max-a.max);
if(A[0].max!==367)throw Error("base");
const cache=new Map();
function children(R){
 const key=R.join(',');if(cache.has(key))return cache.get(key);
 let a=[];for(let j=0;j<Q[R.length];j++){let r=[...R,j];a.push({R:r,...scan(r)});}
 a.sort((a,b)=>b.max-a.max);cache.set(key,a);return a;
}
for(let depth=12;depth<=12;depth++){
 let best=0,winners=[],tested=Array(depth).fill(0);
 for(const seed of [[8,8,6,9,16,16,29,30,27,17,57],[12,15,12,12,25,13,20,20,41,51,30]]){
 let rr=seed;while(rr.length<depth){rr=children(rr)[0].R;}best=Math.max(best,scan(rr).max);
 }
 function walk(list){
  for(const z of list){
   if(z.max<best)break;
   const k=z.R.length;tested[k-1]++;
   if(k===depth){
    if(z.max>best){best=z.max;winners=[];}
    const {end}=scan(z.R);let p=end,w=[];
    while(D[p]>0){
     let g=G.find(g=>p>=g&&D[p-g]===D[p]-1);w.push(g);p-=g;
    }
    winners.push({R:z.R,max:best,start:p+cut,span:end-p,word:w.reverse().join("")});
   }else walk(children(z.R));
  }
 }
 walk(A);
 
 onRow({p:Q[depth-1],best,winners,tested});
}


if(rows.length!==1||rows[0].p!==61||rows[0].best!==266||rows[0].winners.length!==2)throw Error("ceiling");
const word="59795199335735151951575753339375157951531993935339193953339733539195373935157351533375915753313395919957993593733951953393759799513399575937335933933319519515333757359195337579573953997959135337357539391395799515979935375919995399915151959979593397951515315139575379";
if(word.length!==266||/[^13579]/.test(word))throw Error("word");
const marks=[0];for(let h of word)marks.push(marks.at(-1)+2*Number(h));
const isPrime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
if(marks.at(-1)!==2820)throw Error("span");
for(let p=2;p<=marks.length;p++)if(isPrime(p)&&new Set(marks.map(x=>x%p)).size===p)throw Error("obstruction "+p);
let prev=2,run=0,start=0,small=0;const G0=new Set([2,6,10,14,18]);
for(let p=3;p<=61+267*18;p++)if(isPrime(p)){
 if(G0.has(p-prev)){if(!run)start=prev;run++;if(start<=61)small=Math.max(small,run);}else run=0;
 prev=p;
}
if(small!==4)throw Error("small starts");
console.log(rows,small);
```
