# One extra hole: near-sharp verification independent of owner arity

[Hadamard’s two-layer bound](https://github.com/eliottcassidy2000/math/blob/43d8bda5cf5725a71261df845b5f7c843141b6d1/research/gilbreath-moving-hole-near-sharp-cut-verifier.md) bounds the number of exceptional sites by 2s for a bank s sites above the sharp size. Branching over the literals of those sites takes a polynomial with exponent depending on s when owner arities are unbounded. Here is an arity-independent **fixed-parameter algorithm**, in the restricted but exact case where the two endpoints have **the same holes** and the target is **one more hole**.

Let k be the number of switches. Retain all common holes first, so they are a constant and can be suppressed. There are k+s interior sites. A proper mixture passes if at least one of these interior sites is visible. Precheck the singleton and co-singleton mixtures (otherwise return a counterexample). Every interior site has two nonempty owner sets. Write e for the number of exceptional sites, including invisible ones, and m=k+s−e for the number of ordinary arrows. Then e≤2s by the two-layer count.

## At most 2s genuinely branching switches

An outdegree-zero switch must be saved, at its singleton, by an exceptional site. Each exceptional site covers at most one singleton, hence there are at most e zero outdegrees. The sum of positive outdegree excesses is exactly m−k plus the number of zeros, at most s. Thus at most s switches have outdegree ≥2, and by the co-singleton check at most s have indegree ≥2. **Branch on their truth assignments, not the owner literals.** The remaining ordinary graph consists of directed paths, cycles and isolated vertices, with some path ends pinned by the guessed switches. Zero-degree ends need not be guessed.

## The path state masks which exceptional sites are already blocked

To refute the bank we need all ordinary arrows and all exceptional sites invisible, with at least one switched and one unswitched coordinate. If x_i indicates a switch, each ordinary arrow i→j requires x_i≤x_j. Check edges wholly inside the guessed set. A path is then a run of zeros followed by a run of ones, with at most length+1 possible seam positions subject to the endpoint pins. A cycle has only the two constant choices.

At each coordinate, a zero blocks all exceptional sites that name it as an old owner, and a one blocks all exceptional sites that name it as a new owner. Thus each component choice yields an e-bit mask of blocked exceptional sites plus two flags recording whether each of the truth values occurred. A never-visible site needs no bit. Record the mask of the guessed vertices, then combine component masks by OR, retaining a witness for each reachable mask. A full mask with both flags returns a proper mixture that refutes the bank; no such mask proves validity. This uses only **2^(4s+2) · poly(input size)** work: ≤2^(2s) guesses, ≤2^(2s+2) masks per guess, and only linearly many component choices summed over the paths and cycles. Owner arities enter only the input processing, not the exponent. If the bank omits a common hole, Hadamard’s defect bound says that passing the boundary tests requires s≥k−1; for that case exhaustive mixture checking already uses at most 2^(s+1) mixtures.

The implementation below returns an explicit bad mixture or null. It agrees with exhaustive search on 1,440 small mutated-cycle banks and accepts each tested exact split transfer through k=30. It does not cover exclusive endpoint holes, an extra-hole target larger than one, or actual consecutive prime occurrence.

## Three archive draws

- [Few-cycle tournament exits](https://github.com/eliottcassidy2000/math/blob/1df3d50e930d83c0a98c07cac76f44a6d9ff48fb/05-knowledge/hypotheses/HYP-9459-few-cycle-tournaments-by-minimum-out-degree-f-2n-9-and-2f-2n-11-and-the-out-degree-1-lemma-for-one-and-two-cycles.md): a sole outgoing edge creates a deterministic segment. Here the two degree budgets leave few true branching vertices.
- [Common-certificate notes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/common-error-certificate/archive-notes.md): require the same object to satisfy all checks. Here the union of masks must arise from a single globally consistent mixture.
- [Project 11 primitive rays](https://github.com/eliottcassidy2000/abstract-structures/blob/25d95f8b15404027f5abe7911f61008cfc8753d1/translations/absolute-shtuka/primitive-rays-versus-marked-packet-progressions.md): replace concrete candidates by the exact observable they leave. Here all path completions yielding the same blocked-site mask are interchangeable for future components after guessing junctions.

```js
const bit=i=>1n<<BigInt(i);
const one=x=>x>0n&&(x&(x-1n))===0n;
const has=(x,i)=>(x&bit(i))!==0n;
const idx=x=>x.toString(2).length-1;
function brute(k,b){
 const all=bit(k)-1n;
 for(let S=1n;S<all;S++)if(!b.some(([a,c])=>(a&S)===a&&!(c&S)))return S;
 return null;
}
function badMixture(k,bank){
 // Common holes have already been removed. No exclusive endpoint holes.
 if(bank.some(([a,b])=>!a||!b))throw Error("exclusive site");
 const all=bit(k)-1n;
 for(let i=0;i<k;i++)for(const S of [bit(i),all^bit(i)])
  if(!bank.some(([a,b])=>(a&S)===a&&!(b&S)))return S;
 const out=Array.from({length:k},()=>[]),inc=Array.from({length:k},()=>[]),E=[];
 let exceptions=0;
 for(const [a,b] of bank){
  if(a&b){exceptions++;continue;}
  if(one(a)&&one(b)){out[idx(a)].push(idx(b));inc[idx(b)].push(idx(a));}
  else{E.push([a,b]);exceptions++;}
 }
 const s=bank.length-k;
 const B=Array.from({length:k},(_,i)=>i).filter(i=>out[i].length>1||inc[i].length>1);
 if(exceptions>2*s||B.length>2*s)throw Error("boundary accounting");
 const br=new Set(B),seen=new Set(B),paths=[],cycles=[];
 for(let i=0;i<k;i++)if(!seen.has(i)&&(!inc[i].length||br.has(inc[i][0]))){
  const seq=[];let j=i;
  while(j!==undefined&&!br.has(j)){seq.push(j);seen.add(j);j=out[j][0];}
  paths.push([seq,inc[i][0],j]);
 }
 for(let i=0;i<k;i++)if(!seen.has(i)){
  const seq=[];let j=i;
  do{seq.push(j);seen.add(j);j=out[j][0];}while(j!==i);
  cycles.push(seq);
 }
 const zero=Array(k).fill(bit(E.length)),ones=Array(k).fill(bit(E.length+1));
 for(let j=0;j<E.length;j++)for(let i=0;i<k;i++){
  if(has(E[j][0],i))zero[i]|=bit(j);
  if(has(E[j][1],i))ones[i]|=bit(j);
 }
 const target=bit(E.length+2)-1n;
 function attempt(W){
  let mask=0n;
  for(const i of B){
   if(has(W,i)&&out[i].some(j=>br.has(j)&&!has(W,j)))return null;
   mask|=has(W,i)?ones[i]:zero[i];
  }
  let dp=new Map([[mask,W]]);
  function join(opts){
   const nd=new Map();
   for(const [u,x] of dp)for(const [v,y] of opts)nd.set(u|v,x|y);
   dp=nd;
  }
  for(const seq of cycles){
   let a=0n,b=0n,z=0n;
   for(const i of seq){a|=zero[i];b|=ones[i];z|=bit(i);}
   join([[a,0n],[b,z]]);
  }
  for(const [seq,l,r] of paths){
   const n=seq.length, suffix=Array(n+1).fill(0n), switchOn=Array(n+1).fill(0n),opts=[];
   for(let i=n-1;i>=0;i--){suffix[i]=suffix[i+1]|ones[seq[i]];switchOn[i]=switchOn[i+1]|bit(seq[i]);}
   let prefix=0n;
   for(let i=0;i<=n;i++){
    if(!(i>0&&l!==undefined&&has(W,l))&&!(i<n&&r!==undefined&&!has(W,r)))opts.push([prefix|suffix[i],switchOn[i]]);
    if(i<n)prefix|=zero[seq[i]];
   }
   join(opts);
  }
  return dp.get(target)??null;
 }
 function search(j,W){
  if(j===B.length)return attempt(W);
  return search(j+1,W)??search(j+1,W|bit(B[j]));
 }
 return search(0,0n);
}
let seed=78110;
function draw(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
function check(k,sites){
 const S=badMixture(k,sites);
 if((S===null)!==(brute(k,sites)===null))throw Error("census mismatch");
 if(S!==null&&sites.some(([a,b])=>(S&a)===a&&!(S&b)))throw Error("bad witness");
}
for(let k=3;k<=10;k++)for(let j=0;j<180;j++){
 const sites=Array.from({length:k},(_,i)=>[bit(i),bit((i+1)%k)]), n=1<<k;
 for(let z=0;z<4;z++){
  const type=draw(4),at=draw(sites.length),A=BigInt(1+draw(n-1)),B=BigInt(1+draw(n-1));
  if(type===0)sites.push([A,B]);
  else if(type===1)sites[at]=[A,B];
  else{
   const [a,b]=sites[at],z=bit(draw(k));
   if(!(z&(a|b)))sites.splice(at,1,[a|z,b],[a,b|z]);
  }
 }
 check(k,sites);
}
for(let n=3;n<=30;n++){
 const cyc=Array.from({length:n},(_,i)=>[bit(i),bit((i+1)%n)]);
 const [a,b]=cyc[0],z=bit(2);
 cyc.splice(0,1,[a|z,b],[a,b|z]); 
 if(badMixture(n,cyc)!==null)throw Error("valid split rejected");
}

```
