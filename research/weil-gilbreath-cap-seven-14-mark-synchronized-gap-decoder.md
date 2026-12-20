# A single 14 mark synchronizes the capped Gilbreath gap decoder

Let the successive gaps of a finite integer tape belong to {2,6,10,14}, and suppose all the tape's vertices avoid 0 modulo 3. Observe the two bit strings B=1[g=6 or 14] and H=1[g=14]. These are respectively the input to the [exact late integer Rule 90 reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md) and the [marked 14-support quotient](https://github.com/eliottcassidy2000/math/blob/45892f41fc96120feed0363fa79c0705a8672bcf/research/nemenyi-gilbreath-68-gap-fourteen-support-quotient.md).

**Exact all-length decoder.** If H has at least one 1, the two strings determine the full gap word and starting residue modulo 3 without any CRT phase input. If H is zero, knowing the starting residue still determines the word; without it, there are at most two words.

Indeed, the pair (B,H) identifies every 6 and 14, and leaves only 2 versus 10. A 6 preserves the starting residue. A 14, congruent to 2, must go from 2 to 1. At an ambiguous gap the residue must switch: from 1 it switches by 10 (residue 1), and from 2 by 2 (residue 2). Run forwards and backwards from any 14; inconsistent prescribed 14s simply invalidate the input. When there is no 14, the only ambiguity is the global starting-residue choice, which interchanges all 2 and 10 gaps. This treats actual prime runs starting above 3, but does not show that an admissible word occurs on primes.

Neither observation alone suffices even with a known starting residue, a 14 present, and actual adjacency. The prime runs starting at 941 and 2351 have words (6,6,14) and (6,14,6), same B=111 and starting residue 2. The runs at 827 and 941 have (2,10,14) and (6,6,14), same H=001 and starting residue 2. Direct prime enumeration of these little intervals verifies adjacency.

## The two-hole families at length 66

In [the length-66 catalog](https://github.com/eliottcassidy2000/math/blob/166e81797a53698203327e0b85a5ca968fc72dd9/research/hadamard-gilbreath-cap-seven-66-excluded-through-10e20.md), 320 of 23,272 admissible shapes have two possible starting residues mod 19. They fall into eight 40-word groups, by unordered pair of CRT phases and total span. In *each* group the two observers factor differently: B has six receipts with fiber sizes 4,4,8,8,8,8, and H has eight receipts with sizes 4,4,4,4,6,6,6,6. Joint fibers are all singletons, by the general decoder.

The representative group with pair (11353957,187479907) and span 592 has 61 compulsory vertices and six ordered pairs of alternative offsets:
```
(76,84) (90,94) (382,390) (472,480) (510,514) (546,550)
```
Choose one offset per pair, with lower=0. Of the 64 choices, exactly 40 survive: when x2=0, x1 and x5 are free; when x2=1, x1=1 and x5=0. The other three switches are free. On this representative, B reads precisely (x2,x5,x6) and H reads precisely (x1,x3,x4), up to fixed recoding. Thus the skew fibers come from the two exclusions at the shared switch x2 rather than any additional parity information. The same grammar applies to the other groups by endpoint changes, translation of the internal offsets, or reflection and bit reversal. The CRT phase remains separate from the gap word: each pair agrees at every base-wheel prime except 19. If you know only the gap word, you cannot choose between its two residue lifts.

The observation merge is exact *before* clipping. It does not invert a late Rule 90 snapshot: already at depth 64 the 320 shapes give only the two-bit words 00, 01, 10 with multiplicities 160,80,80. This is a direct application of the [clipped seam distinction](https://github.com/eliottcassidy2000/math/blob/d31ce7cde6d20a3a4e77b9c9c1a61498a479c65c/research/lagrange-gilbreath-adjacent-swap-exact-clipped-lifetime.md): the observation plane matters. Nor is it a proof of an unbounded Gilbreath wall.

## Adding 18 needs positions, not just a count

For the wider alphabet {2,6,10,14,18}, adding the named support of 18 restores the exact decoder: 18 preserves the mod-3 state like 6. Merely retaining the count of 18s does not suffice. Starts 42989 and 160169 give actual consecutive-prime words (14,10,6,18) and (14,18,6,10). They have the same B, H, starting residue even modulo 30, total span 48, and one 18 each. Their depth-three integer outputs are respectively 8 and 0. The edit moves a residue-preserving step across an unmarked flip; it preserves the reset, observations and total width, but the integer dynamics read the order. This strengthens the observation collision in the [cap-nine Rule 90 test](https://github.com/eliottcassidy2000/math/blob/ee4146fc2468058ac7944bf73e83177902365d0d/research/riemann-gilbreath-odd-cap-nine-integer-rule90-break.md) by keeping both named 14-support and the count of 18s equal.

## Exact replay

The ordered half-gap wheel generator below is adapted from [Gauss's length 68 construction](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md). The cut is preceded by seven forbidden sites, so no legal gap can cross it. Each possible 23-phase is tried. For every endpoint with maximal path length at least 66, walk all paths back for exactly 66 steps; a prefix whose maximal length is less than the remaining target cannot be used. Then apply the remaining primes up to 67 and deduplicate the gap words. A larger prime cannot have all residues covered by 67 marks.

```js
const wheel=(()=>{
const P=[3,5,7,11,13,17,19],M=P.reduce((a,b)=>a*b,1),gaps=[1,3,5,7],A=new Uint8Array(M).fill(1);
for(const p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
let cut=-1;for(let j=0;j<M;j++)if([0,1,2,3,4,5,6].every(i=>!A[(j+i)%M])){cut=(j+7)%M;break;}
const D=new Int16Array(M),Q=[29,31,37,41,43,47,53,59,61,67,71,73,79,83],full=Q.map(p=>(1n<<BigInt(p))-1n);
let mx=0,all=[],W=new Set, fail={},tries=0;
for(let r=0;r<23;r++){
 D.fill(-1);let E=[],max=0;
 for(let i=0,j=cut,q=(cut+r*M)%23;i<M;i++){
  if(A[j]&&q!==11){
   let b=0;for(const h of gaps)if(i>=h&&D[i-h]>=0)b=Math.max(b,1+D[i-h]);D[i]=b;
   max=Math.max(max,b);if(b>=66)E.push(i);
  }
  if(++j===M)j=0;if(++q===23)q=0;
 }
 if(max>mx)mx=max;
 all.push({r,max,E:E.length});
 if(max>=66){function bt(i,t){
   if(t.length===66){tries++;const word=[...t].reverse(), mask=Q.map(()=>1n);let x=0;for(const h of word){x+=h;Q.forEach((p,j)=>mask[j]|=1n<<BigInt(x%p));}
    const z=mask.findIndex((b,j)=>b===full[j]);if(z<0)W.add(word.join(","));else fail[Q[z]]=(fail[Q[z]]||0)+1;return;}
   for(const h of gaps)if(i>=h&&D[i-h]>=65-t.length){t.push(h);bt(i-h,t);t.pop();}
 }for(const i of E)bt(i,[]);}

}
return {M,cut,mx,all,W:W.size,words:[...W],first:[...W][0],fail,tries};
})();
const mod=(x,m)=>(x%m+m)%m, groups={};
const chk=(v,s)=>{if(!v)throw Error(s)};
chk(wheel.W===23272,"word count");
for(const s of wheel.words){
 let x=0,w=[0,...s.split(",").map(d=>x+=2*Number(d))];
 let M=2,R=[1];
 for(const p of [3,5,7,11,13,17,19,23]){
  let N=[],bad=new Set(w.map(x=>mod(-x,p)));
  for(let a of R)for(let k=0;k<p;k++)if(!bad.has((a+k*M)%p))N.push(a+k*M);
  R=N;M*=p;
 }
 chk(R.length===1||R.length===2,"lifts");
 if(R.length===2){
  chk([2,3,5,7,11,13,17,23].every(p=>(R[0]-R[1])%p===0),"phase");
  const key=[...R.sort((a,b)=>a-b),x].join(":");
  (groups[key]??=[]).push(w);
 }
}
const keys=[
 "11353957:187479907:592","11353957:187479907:600",
 "11353961:187479911:588","11353961:187479911:596",
 "35612363:211738313:596","35612363:211738313:600",
 "35612371:211738321:588","35612371:211738321:592"
];
chk(Object.keys(groups).sort().join()===keys.sort().join(),"groups");
const hist=a=>{const H={};for(const x of a)H[x]=(H[x]||0)+1;return H};
const vals=H=>Object.values(H).sort((x,y)=>x-y).join();
const sig=(w,f)=>w.slice(1).map((x,i)=>+f(x-w[i])).join("");
let late=[];
for(const [k,L] of Object.entries(groups)){
 const I=L[0].filter(x=>L.every(w=>w.includes(x)));
 const V=[...new Set(L.flat())].filter(x=>!I.includes(x)).sort((x,y)=>x-y);
 chk(I.length===61&&V.length===12&&L.length===40,"size");
 const bits=L.map(w=>Array.from({length:6},(_,i)=>{
  chk(w.includes(V[2*i])!==w.includes(V[2*i+1]),"pair");
  return +w.includes(V[2*i+1]);
 }));
 const spells=new Set(bits.map(b=>b.join("")));
 for(let j=0;j<64;j++){
  let b=Array.from({length:6},(_,i)=>(j>>i)&1);
  const good=k.startsWith("113")
   ?(!b[1]||(b[0]&&!b[4])): (b[4]||(b[1]&&!b[5]));
  chk(spells.has(b.join(""))===!!good,"clauses");
 }
 const H=L.map(w=>sig(w,g=>g===14)), B=L.map(w=>sig(w,g=>g%8===6));
 chk(vals(hist(H))==="4,4,4,4,6,6,6,6"&&vals(hist(B))==="4,4,8,8,8,8","fibers");
 chk(new Set(H.map((h,i)=>h+B[i])).size===40,"joint");
 B.forEach(b=>late.push(String(b[0]^b[64])+String(b[1]^b[65])));
}
chk(JSON.stringify(Object.entries(hist(late)).sort())==='[["00",160],["01",80],["10",80]]',"depth 64");
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
for(const [a,word] of [[827,[2,10,14]],[941,[6,6,14]],[2351,[6,14,6]],[42989,[14,10,6,18]],[160169,[14,18,6,10]]]){
 let p=a;chk(prime(p),"start");
 for(const g of word){
  chk(prime(p+g)&&Array.from({length:g-1},(_,i)=>p+i+1).every(n=>!prime(n)),"adjacency");
  p+=g;
 }
}
const end=w=>w.length===1?w[0]:end(w.slice(1).map((x,i)=>Math.abs(x-w[i])));
chk(end([14,10,6,18])===8&&end([14,18,6,10])===0,'18 collision');
```
