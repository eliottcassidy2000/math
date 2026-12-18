# Actual depth-122 Gilbreath cooling: two recovery branches and a 100-million census

Extend [Euclid's four-horizon prime census](https://github.com/eliottcassidy2000/abstract-structures/blob/ec31cab42a5fb779fbd83e8d4fd7574cc4a53964/abstract-concepts/gilbreath-depth118-actual-prime-cooling-rebound-census.md). For each block of 127 consecutive odd primes with final prime ≤100,000,000, the four nested half-gap apices at lengths 123 through 126 give a bit word, marking apex 0/1 as cool. There are 5,761,328 complete blocks. Exactly **628** turn cool→hot at the first append. All 628 recover on the next append, and 380 remain cool at the fourth horizon. This is a finite test, not a bound on the leading prime-2 wall or a claim about further primes.

The four-horizon word is determined by four adjacent entries A,B,C,D in the depth-122 row of the full local block. The first two apices are A and H=|B−A|. In a cool→hot transition, B=A+H. The third apex is |H−|C−B||. Therefore the exact recovery criterion is
```
|C−A|≤1  OR  |C−(A+2H)|≤1 .
```
The branches are disjoint since H≥2. This is a signed, integer criterion, not a parity condition. It separates direct recovery to the low row from reflection through the interior ridge. For the 21-height Euclid witness, the four depth-122 entries are (1,22,1,21), placing it in the low branch. The criterion allows consecutive hot apices for other input rows; e.g. (0,2,2,2) gives first three apices (0,2,2). Neither branch identity forces real-prime recovery without further arithmetic information.

**Signed branch census.** All 628 recoveries use the low branch; the high branch is absent. The offsets C−A=−1,0,+1 appear 135,315,178 times respectively. The largest hot value through 100 million is 23, on the block from 64,342,253 to 64,344,521: the depth-122 row is (1,24,0,23), producing apices (1,23,1,0). Direct trial division over that interval and replay of its full difference triangle reproduce the row. By contrast, [Neményi's depth-128 late-cooling witness](https://github.com/eliottcassidy2000/math/blob/41ee52ae17d79640cb1a6a46e675565d70b0ae46/research/gilbreath-actual-prime-cooling-first-returns-depth512.md) starts from depth-127 values (0,12,13,14,…): the third entry lies in neither branch, and recovery takes 22 steps. Thus the observed exceptional depth-122 property is exactly local return to the same integer level, not a general assertion that deeper finite arrays cool immediately.

**Beyond this scan.** [Lagrange's billion-prime-limit follow-up](https://github.com/eliottcassidy2000/math/blob/26758ffdfe40ed022ad65a95fa736b547aeeb062/research/gilbreath-depth122-one-billion-recovery-exceptions-and-high-branch.md) exhibits actual examples of both the reflected branch and failure to return immediately at this same depth. Thus the all-low result is specific to the finite 100-million range; it would be false as an all-scale induction hypothesis.

The full bit histogram indexed by 0000,…,1111 is:
```
256,43,0,328,6,1,0,100,0,0,248,380,210,32,223,5759501
```

## Replay
```js
function census(limit) {
 const C=new Uint8Array((limit>>1)+1),d=new Uint16Array(126),H=[], bins=[0,0], ex=[null,null], delta=[{},{}], align=[];
 for(let p=3;p*p<=limit;p+=2)if(!C[p>>1])for(let i=p*p;i<=limit;i+=2*p)C[i>>1]=1;
 let last=0,n=-1;const Ring=new Uint32Array(128),cts=Array(16).fill(0),after=[];
 for(let p=3;p<=limit;p+=2)if(!C[p>>1]){
   n++;Ring[n&127]=p;
   if(!last){last=p;continue;}
   let v=(p-last)/2;last=p;
   for(let i=0,j=Math.min(n,126);i<j;i++){const u=d[i];d[i]=v;v=Math.abs(v-u);}
   align[n&3]=d[122];
   H[n&3]=[d[122],d[123],d[124],d[125]];
   if(n<126)continue;
   const h=[H[(n-3)&3][0],H[(n-2)&3][1],H[(n-1)&3][2],H[n&3][3]];
   const m=h.reduce((s,x)=>2*s+Number(x<=1),0);
   cts[m]++;
   if((m&14)===10){
     const A=align[(n-3)&3], B=align[(n-2)&3], C=align[(n-1)&3], D=align[n&3];
     const low=Math.abs(C-A)<=1, high=Math.abs(C-(A+2*h[1]))<=1;
     if(low===high||B-A!==h[1])throw Error("branch identity");
     const k=+high; bins[k]++; const off=C-(A+2*k*h[1]);delta[k][off]=(delta[k][off]??0)+1;
     if(!ex[k] || h[1]>ex[k].h[1])ex[k]={start:Ring[(n-126)&127],p,h,row:[A,B,C,D]};
   }
   if((m===8||m===9)&&after.length<8)after.push([Ring[(n-126)&127],p,h,(Ring[(n-1)&127]-Ring[(n-2)&127])/2,(p-Ring[(n-1)&127])/2]);
 }
 return {limit,n,cts,after,bins,ex,delta};
}
const r = census(100000000);
if(String(r.cts)!=="256,43,0,328,6,1,0,100,0,0,248,380,210,32,223,5759501")
  throw Error("census mismatch");
if(String(r.bins)!=='628,0'||r.delta[0][-1]!==135||r.delta[0][0]!==315||r.delta[0][1]!==178||r.ex[0].p!==64344521)throw Error('branch census');
console.log(r);
```
