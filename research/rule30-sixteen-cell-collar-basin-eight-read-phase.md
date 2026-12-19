# Rule 30's 16-cell moving collar: one attractor, eight phase reads

The [first backward collar check](https://github.com/eliottcassidy2000/math/blob/d82fb9bd556269985d32acf833b61e915804b89e/research/rule30-sharp-four-phase-first-ancestor-collar-budget.md) had a four-phase read budget. Here ask a different question: start with an arbitrary finite row and inspect its first 16 cells relative to its moving left rim. Which phase of the eventual collar cycle will this prefix enter?

**Result.** Every such collar lies in the single four-cycle basin of the singleton collar, with sharp maximum entry time 19. The eventual phase is determined by the first eight *free* bits, offsets 1–8 from the left rim (offset 0 is always 1). All eight reads are necessary in the worst case, even with adaptive choice of individual bit reads. The four phase weights from uniform random prefixes are (89,36,71,60)/256. These are also the exact proportions of all oldest collar words giving any fixed genuine late collar, with the phase index shifted by the number of steps, once that number reaches 19.

The left-oriented recurrence closes on the first 16 sites, since the next bit at offset j reads only previous offsets j,j−1,j−2. In bitmask notation this gives F below. The proof checks every odd 16-bit word (all are actual prefixes of finitely supported seeds), records its first entry into the known singleton cycle, and subtracts elapsed time modulo four to keep the phase label anchored. The prefix with ones only at offsets 0 and 3 takes exactly 19 steps. The certificate also checks that all bits beyond offset 8 disappear from the phase function.

For the lower bound, the parity-signed sum of each of the four phase indicators on the eight-bit cube is nonzero. A depth-seven exact bit decision tree partitions the input cube into leaves each fixing at most seven bits. Parity takes each sign equally often on each such leaf. Consequently every phase indicator would have signed sum zero, a contradiction. Restricting the unused later bits to zero makes this apply to any strategy querying the whole collar too.

```js
const full=65535, F=x=>(x^((x<<1)&x)^(x<<1)^(x<<2))&full;
let S=[1]; for(let i=0;i<17;i++)S.push(F(S.at(-1)));
const C=[S[16],S[17],S[14],S[15]],P=[];
if(new Set(C).size!==4||C.some((v,i)=>F(v)!==C[(i+1)%4]))throw Error("cycle");
let max=0,witness;
for(let x=1;x<=full;x+=2){
 let y=x,n=0;
 while(!C.includes(y)&&n<20){y=F(y);n++;}
 if(n>=20)throw Error("other basin");
 if(n>max){max=n;witness=x;}
 P.push((C.indexOf(y)-n%4+4)%4);
}
if(max!==19||witness!==9)throw Error("entry");
const counts=Array(4).fill(0),paritySums=Array(4).fill(0);
for(let i=0;i<P.length;i++){
 if(P[i]!==P[i&255])throw Error("early bit dependence");
}
for(let i=0;i<256;i++){
 let p=0;for(let b=i;b;b>>=1)p^=b&1;
 counts[P[i]]++;paritySums[P[i]]+=p?-1:1;
}
if(String(counts)!=="89,36,71,60"||String(paritySums)!=="-1,2,1,-2")throw Error("phase certificate");
```

The convergence and read claims are about a fixed-width moving rim. They do not imply convergence or periodicity of the stationary central column.
