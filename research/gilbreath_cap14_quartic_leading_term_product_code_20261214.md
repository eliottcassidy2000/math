# One quartic monomial suffices: the leading coefficient space is a product code

The [atlas degree ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/3094028a92b6a7ff60e6d0c83027ccad602211be/abstract-concepts/gilbreath-unflagged-bit-error-degree-four-versus-seven-taps.md) says every optimal six-tap layout for one unflagged raw bit flip on the 58-label cap-14 45/1/10 full-shape chart needs degree four. [Hardy's group certificate](https://github.com/eliottcassidy2000/math/blob/b7d3025af6df05e6bee576852c317939f5918cfd/research/hardy_cap14_quartic_wrong_bit_five_pair_obstruction_20261214.md) says it takes five shape pairs to force that degree. The degree obstruction is joint, but **only one quartic monomial** is needed to resolve it.

On each of the eight optimal layouts, the full affine space of possible degree-four leading parts has exactly 128 elements. Up to a permutation of the 15 quartic coefficient positions, it consists of:
- two forced zeros;
- one freely chosen singleton;
- five independent pairs of equal coefficients;
- one pair of opposite coefficients.

The seven free choices given by these groups are independent: coordinate relations give an upper bound of 128 and elimination attains it. Hence the weight enumerator is exactly **2z(1+z)(1+z²)^5**. There are two choices with a single leading monomial on every support, and in each case the two monomials have three variables in common. Every leading part has 8 lifts with zero constant, or 16 with constant included; thus 2048 degree-at-most-four checks per layout.

For ordered taps `30,32,36,136,138,140`, the one-term choices are masks 51 and 54 (LSB for the first tap), namely x32·x138·x140 times x30 or x36. For the first choice, an explicit checksum is the XOR of the monomials with masks
```
2 3 4 5 6 8 9 10 18 20 24 32 33 35 36 40 48 51
```

## Exact replay

Take `Y,C,A,test` from the [base chart replay](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md). For each optimal support, a separation and twelve ball equalities per pair form the joint equations. Eliminate nonconstant terms of degrees 1–3 first. On the resulting constraints, enumerate the 2^15 leading coefficient choices. Coordinate signatures over the admitted choices certify constants, equalities, and complements; 128 choices certify no further coupling.

```js
const choose3=L=>L.flatMap((a,i)=>L.slice(i+1).flatMap((b,j)=>L.slice(i+j+2).map(c=>[a,b,c])));
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const L=[...Array(64).keys()].filter(i=>pop(i)>0&&pop(i)<=3), H=[...Array(64).keys()].filter(i=>pop(i)===4), Q=L.concat(H);
const V=Array.from({length:64},(_,x)=>Q.reduce((v,m,i)=>v|((x&m)===m?1n<<BigInt(i):0n),0n));
const hi=1n<<BigInt(Q.length), low=(1n<<BigInt(L.length))-1n;
let out=[];
for(const a of choose3(C[0]))for(const b of choose3(C[1])){
 const T=[...a,...b].sort((x,y)=>x-y);
 if(!test(Y,T,1,'bit'))continue;
 const z=Y.map(y=>T.reduce((v,p,i)=>v|(y[p]<<i),0)),B=new Map(),R=[];
 function equation(w){
  while(w&low){let l=(w&low)&-(w&low);if(!B.has(l)){B.set(l,w);return;}w^=B.get(l);}
  if(w)R.push(Number(w>>BigInt(L.length)));
 }
 z.forEach((x,i)=>{
  if(!(i&1))equation(V[x]^V[z[i+1]]^hi);
  for(let q=0;q<6;q++)equation(V[x]^V[x^(1<<q)]);
 });
 let n=0,opt=[],min=16,P=[];
 for(let h=0;h<1<<15;h++){
  if(!R.every(v=>(pop(v&h)&1)===(v>>15)))continue;
  n++;P.push(h);
  if(pop(h)<min){opt=[];min=pop(h);}
  if(pop(h)===min)opt.push(H.filter((_,i)=>h>>i&1));
 }
 
 const groups=[];
 for(let j=0;j<H.length;j++){
   const sig=P.map(h=>h>>j&1).join(""), comp=sig.replace(/[01]/g,v=>1-Number(v));
   const g=groups.find(g=>g.sig===sig||g.sig===comp);
   if(g)g.co.push([H[j],Number(g.sig!==sig)]);
   else groups.push({sig,co:[[H[j],0]]});
 }
 A(P.length===128&&L.length-B.size===3);out.push({T,opt,groups:groups.map(g=>[g.sig.includes('1')?'nonzero':'zero',g.co])});
}
A(out.length===8);
for(const r of out){
 const sig=r.groups.map(([t,c])=>[t,c.length,c.reduce((s,x)=>s+x[1],0)].join()).sort().join("|");
 A(sig==="nonzero,1,0|nonzero,2,0|nonzero,2,0|nonzero,2,0|nonzero,2,0|nonzero,2,0|nonzero,2,1|zero,2,0");
}
console.log(out);
```

Here bit-error neighborhoods are on the tapped coordinates. Neither the product structure nor the checksum is asserted for corrupted registers, different target fibers, or the prime-2 wall.
