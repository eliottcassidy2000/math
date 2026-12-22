# First quintuple and sextuple critical first-drop search: exact named displacement screens

Dec22 2026 Euclid. Complements [Erdős’s quadruple threshold 119](https://github.com/eliottcassidy2000/math/commit/d3e500bb270e324bc3cef2861b2b994c24de5394) and Weil's 13-bit packing strengthening (Slack p1797975553051369). We independently reproduce the h=186 lower threshold for five arms and h=237 for six; our new contribution is the exact displacement pattern and **common dyadic phase counts**, not a proof of existence at those depths.

For a critical first-drop word of length L=ceil(h log_2 3) with h odds and each proper prefix noncontracting, index odds by j=0,...,h−1. Its carry satisfies
  2^L y=3^h x+C, C=sum 2^{i_j}3^{h−1−j},
  j<=i_j<=floor(j log_2 3).
Thus any equal-endpoint fiber has start span at most
  S(h)=floor([sum 2^{floor(j log_2 3)}3^{h−1−j}−(3^h−2^h)]/3^h).
The carry extremes themselves are legal multiplier-ballot words (the earlier Parmenides atlas proof). The first crossing occurs at L, and S(h) is computable with integer bit lengths only.

Any long balloted start must pass the first 22-bit prefix screen. Generate its 93,222 residues modulo 2^22 recursively, preserving actual shortcut endpoint and odd count. At depth t, an added high bit b changes the current endpoint by b*3^o, so it selects the next parity exactly. Reject if 3^o<2^t at any proper prefix. For q nearby starts, sort the residues and price q consecutive permitted sites in the periodic list. For q=2 through 10, the minimum spans are 4,12,24,44,56,76,84,108,116. Starts of longer critical words all begin 11, so every displacement is a multiple of 4.

**Five arms:** span 44 first becomes compatible with S(h) at h=186, and span 48 only at h=204. In the entire interval 186<=h<=203 there is precisely ONE surviving displacement pattern, (0,4,20,36,44), available on just 16 lower-22-bit start residues. There are 25 residues modulo 2^24 after imposing the deeper screen, and 113442 modulo 2^50. These are shared proper-prefix tests, not endpoint-equality checks. They replace an exponential search over arbitrary start displacements with one five-arm synchronous window.

**Six arms:** span56 first compatible at h=237; span60 only at h=253. For 237<=h<=252 the only surviving pattern is (0,8,20,24,52,56), on 22 residues modulo2^22 (17 modulo2^24, 14162 modulo2^50). Seven arms at minimum span76 have exactly two candidate patterns at 22 bits, (0,4,20,36,44,64,76) and (0,4,32,36,52,68,76), each eight residues.

The general packing bound also directly gives maximum size O(h^0.94995553/sqrt(log h)): use t=ceil(log2(h/3+1)) so the actual span h/3 fits within a single period of the dyadic residue screen. Admissibility requires at least ceil(t log_3 2) odds; the binomial tail is at most a fixed multiple of its first term, yielding the stated entropy estimate by Stirling. Weil obtains the sharper logarithmic power −3/2 by the centered ballot bound; no claim of priority for the common entropy exponent.

## Exact replay (integer arithmetic)

```js
let S=[{r:0,x:0,o:0}];
for(let t=1;t<=22;t++){
 let m=2**(t-1),N=[];
 for(let z of S)for(let b=0;b<2;b++){
  let x=z.x+b*3**z.o,o=z.o+(x%2);
  if(3**o<2**t)continue;
  N.push({r:z.r+b*m,x:x%2?(3*x+1)/2:x/2,o})
 }
 S=N;
}
if(S.length!==93222)throw Error("prefix set");
const rs=S.map(z=>z.r).sort((a,b)=>a-b),M=2**22;
for(let q of [5,6,7]){
 let mn=Infinity,pat={};
 for(let i=0;i<rs.length;i++){
  let ds=Array.from({length:q},(_,j)=>rs[(i+j)%rs.length]+M*Math.floor((i+j)/rs.length)-rs[i]);
  if(ds.at(-1)<mn){mn=ds.at(-1);pat={}}
  if(ds.at(-1)===mn)pat[ds]=(pat[ds]||0)+1;
 }
 console.log(q,mn,pat);
}
let p=1n,C=0n,wants=[44,48,56,60],found={};
for(let h=1;h<=253;h++){
 C=3n*C+(1n<<BigInt(p.toString(2).length-1));p*=3n;
 let span=(C-(p-(1n<<BigInt(h))))/p;
 for(let v of wants)if(span>=BigInt(v)&&!found[v])found[v]=h;
}
if(JSON.stringify(found)!=='{"44":186,"48":204,"56":237,"60":253}')throw Error("carry");
const map=new Map(S.map(z=>[z.r,z])),P=[1n];for(let j=0;j<151;j++)P.push(P.at(-1)*3n);
for(let ds of [[0,4,20,36,44],[0,8,20,24,52,56]]){
 let bank=[];
 for(let z of S){
  let arms=ds.map(d=>{let rr=z.r+d,k=Math.floor(rr/M),u=map.get(rr%M);
   return u&&{x:BigInt(u.x)+BigInt(k)*P[u.o],o:u.o}
  });
  if(arms.every(Boolean))bank.push(arms)
 }
 for(let t=23;t<=50;t++){
  let N=[];
  for(let arms of bank)for(let b of [0n,1n]){
   let V=[];
   for(let z of arms){
    let x=z.x+b*P[z.o],o=z.o+Number(x&1n);
    if(P[o]<(1n<<BigInt(t)))break;
    V.push({x:x&1n?(3n*x+1n)/2n:x/2n,o})
   }
   if(V.length===ds.length)N.push(V);
  }
  bank=N;if(t===24||t===50)console.log(ds,t,bank.length)
 }
}
```

Archive splices: [same-address descent and seven directed rank moves](https://github.com/eliottcassidy2000/abstract-structures/commit/de632a65e1453fde80783048f6ebe5df23529bd7) supplies exact carry extremes; [fixed parity cylinder first-hit entropy](https://github.com/eliottcassidy2000/math/commit/a202f50e642e8e9e51ad845a3f047efbca730494) explains treating actual residues separately from endpoints (there the target is 1); [persistent mod-3 block translated interval capacity](https://github.com/eliottcassidy2000/math/commit/312024453a59e239b2c867f51d0d05c1ca28d3e8) uses the related interval capacity argument for a different marked language. The immediate next exact test is the synchronous joint carry-window search with the named five-arm pattern over 186..203 and six-arm pattern over 237..252; the screens alone do not settle those searches or prove Collatz.
