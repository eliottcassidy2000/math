# The 24 maximal Pollock first-digit charts as a binary readout code

This concerns identifying one of [Fermat's 24 maximal retained sets](https://github.com/eliottcassidy2000/math/blob/1da110294097e04c5664db579b0e48812871ff24/05-knowledge/results/fermat_pollock_erasure_symmetric_sum_four_frobenius_packets_20261212.md) from fixed, distinct mark-membership tests. It is not a redesign of the original first-digit two-read constraints, nor a higher lift or Pollock conjecture claim.

The full labeled binary code has length 18, size 24, weight 11, minimum distance 4. Its unordered pair counts at distances 4,6,8,10,12,14 are 18,30,84,105,36,3. Puncturing to m distinct coordinates has optimal distance:
```
m = 0..6 : 0
m = 7..9 : 1
m = 10..14 : 2
m = 15..17 : 3
m = 18 : 4
```
The smallest banks attaining distances 1,2,3,4 number 684,12,14,1, respectively. Thus zero-error identification takes seven probes, one flagged erasure takes ten, and one wrong reply takes fifteen. One wrong reply plus one flagged erasure needs all eighteen. The usual binary distance condition is distance ≥ 2t+s+1 for t lies and s flagged erasures. Repetition or adaptive questions are not included.

## Exact independent replay from four Frobenius representatives

Encode the field polynomial basis as in Fermat. At each multiplication reduce with z^6=z^4+2z²+2. The codewords are exactly the six Frobenius phases of each printed representative. The difference masks of each pair form a fixed test family; intersect with the observation bank and count ones. Exhaustion below checks all 262,144 banks and is sufficient for the lower bounds, not just the examples.

```js
function mul(a,b){
 let v=Array(11).fill(0),A=[],B=[];
 for(let i=0;i<6;i++){A.push(a%3);B.push(b%3);a=Math.floor(a/3);b=Math.floor(b/3)}
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)v[i+j]+=A[i]*B[j];
 for(let k=10;k>=6;k--){v[k-2]+=v[k];v[k-4]+=2*v[k];v[k-6]+=2*v[k]}
 return v.slice(0,6).reduceRight((x,y)=>x*3+y%3,0);
}
const F=x=>mul(mul(x,x),x);
const seeds=[
 [3,4,5,6,27,28,29,33,34,35,54],
 [3,4,5,6,28,29,34,35,54,55,56],
 [3,4,5,7,8,27,33,34,55,57,59],
 [3,4,5,7,8,27,33,35,56,57,58]
];
const words=seeds.flatMap(a=>{let b=[];for(let j=0;j<6;j++){b.push(a);a=a.map(F)}return b});
const marks=[...new Set(words.flat())].sort((a,b)=>a-b);
const masks=words.map(a=>a.reduce((v,x)=>v|(1<<marks.indexOf(x)),0));
if(marks.length!==18||new Set(masks).size!==24) throw Error("code size");
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};
const D=[],hist={};
for(let i=0;i<24;i++)for(let j=0;j<i;j++){const d=masks[i]^masks[j],h=pop(d);D.push(d);hist[h]=(hist[h]??0)+1}
const opt=Array.from({length:19},()=>[-1,0,-1]);
for(let S=0;S<(1<<18);S++){
 const k=pop(S);let d=99;
 for(const e of D){d=Math.min(d,pop(e&S));if(!d)break}
 if(d>opt[k][0])opt[k]=[d,1,S];else if(d===opt[k][0]) opt[k][1]++;
}
console.log(hist,opt.map(([d,n,S],k)=>[k,d,n,marks.filter((_,i)=>S>>i&1)]));
```

Example minimal banks for distances 1,2,3:
- 3,5,6,7,27,29,34
- 4,6,8,27,28,29,33,34,35,55
- 3,4,5,6,7,8,27,28,29,33,34,35,54,56,58.
