# An exact four-tick Gilbreath cap, with all 16 predecessor prefixes

Extends the [sharp three-tick ledger](shannon-gilbreath-three-tick-great-grandparent-cap-and-binomial-cuts.md). Four consecutive ancestor caps are A,G,C,D; their heights at the last reflection are a,b,c,d respectively. The exact four-tick rectangular reset height can be computed without searching either the first or the deepest ancestor. This is a local oracle, not an improved actual prime prefix.

Define
```
u=|a−b|, v=|b−c|, Y=|u−v|, Z=|v−|c−d||.
F=a−u−Y−|Y−Z|.
```
The post-reflection height after four ticks with no subsequent reflection is F−x(r), where x(r) is the height immediately before the designated last reflection. Thus maximize F; any positive maximum is attained with x(r)=0, because the first reflection is then genuine and F≥0 ensures all later subtractions are nonnegative.

## Eliminate two heights exactly

For fixed b,c, as d runs through its allowed integer interval or parity interval, |c−d| runs through a complete arithmetic progression, with its minimum the distance of c to the allowed set and its maximum attained at an endpoint. Applying |v−·| gives another complete progression Zset by the same rule. For any a the best deepest height therefore replaces |Y−Z| by dist(Y,Zset).

Let H(Y)=Y+dist(Y,Zset), a 2-Lipschitz function of Y. For a≤b write u=b−a; the objective is b−2u−H(|u−v|), nonincreasing in u. Thus the only candidate below b is the largest allowed a≤b. For a≥b write u=a−b. The objective is b−H(|u−v|). In the unmarked case H is nondecreasing on nonnegative integers, so choose the allowed a closest to b+v. In the marked case all allowed Y have fixed parity, hence H is nondecreasing along their lattice of spacing two as well: on that lattice, each upward step increases Y by two while the distance can drop by at most two. Choose the closest allowed a≥b to b+v, checking both neighbors if necessary. This leaves only a scan over b,c, i.e. O((G+1)(C+1)) operations independent of A,D.

If the four predecessor parities at times 0,1,2,3 are p0,p1,p2,p3, the starting ancestor parities are respectively p0, p0⊕p1, p0⊕p2, and p0⊕p1⊕p2⊕p3. This is exact by the first four Pascal rows mod two. Round each cap to its lattice; an empty lattice means the signature is impossible. Negative maxima do not sustain a no-reflection branch. Keep the four-bit prefix fixed when charging later bits from the Pascal syndrome.

## A coupled cut the separate binomial bounds miss

For every input,
```
F ≤ b−Z ≤ c+|c−d| ≤ max(2C,D).
```
The first inequality uses a−u≤b and Y+|Y−Z|≥Z; the second follows from Z≥|b−c|−|c−d|≥b−c−|c−d|. This deepest-two cap is itself sharp when the earlier caps are large: take (a,b,c,d)=(3C,2C,C,0) on the 2C branch, or (2D,D,0,D) on the D branch. In particular C=D=0 forces a four-tick reset of zero, whereas all the separate binomial bounds can grow linearly with A=G. There is no analogous replacement of those joint caps by the third or fourth cap alone.

## Exhaustive replay

```js
function direct(a,b,c,d){
 const u=Math.abs(a-b),v=Math.abs(b-c),Y=Math.abs(u-v);
 return a-u-Y-Math.abs(Y-Math.abs(v-Math.abs(c-d)));
}
function clipdist(t,lo,hi,step){
 let x=Math.max(lo,Math.min(hi,t));
 const r=(x-lo)%step;
 return Math.abs(t-x)+Math.min(r,step-r);
}
function four(A,G,C,D,mask=-1){
 const s=mask<0?1:2,p=i=>mask<0?0:mask>>i&1,
  aa=p(0),bb=p(0)^p(1),cc=p(0)^p(2),dd=p(0)^p(1)^p(2)^p(3);
 const floor=(x,r)=>x-((x-r)%s+s)%s;
 A=floor(A,aa);G=floor(G,bb);C=floor(C,cc);D=floor(D,dd);
 if(A<0||G<0||C<0||D<0)return -Infinity;
 let z=-Infinity;
 for(let b=bb;b<=G;b+=s)for(let c=cc;c<=C;c+=s){
  const v=Math.abs(b-c),r0=clipdist(c,dd,D,s),r1=Math.max(Math.abs(c-dd),Math.abs(c-D));
  const S0=clipdist(v,r0,r1,s),S1=Math.max(Math.abs(v-r0),Math.abs(v-r1));
  const F=a=>{
   if(a<aa||a>A)return;
   const u=Math.abs(a-b),Y=Math.abs(u-v);
   z=Math.max(z,a-u-Y-clipdist(Y,S0,S1,s));
  };
  F(floor(Math.min(A,b),aa));
  const lo=floor(b+s-1,aa),mid=floor(b+v,aa);
  if(lo<=A){F(Math.max(lo,Math.min(A,mid)));F(Math.max(lo,Math.min(A,mid+s)));}
 }
 return z;
}
let n=0;
for(let A=0;A<=8;A++)for(let G=0;G<=8;G++)for(let C=0;C<=8;C++)for(let D=0;D<=8;D++){
 const w=Array(16).fill(-Infinity);
 for(let a=0;a<=A;a++)for(let b=0;b<=G;b++)for(let c=0;c<=C;c++)for(let d=0;d<=D;d++){
  const u=Math.abs(a-b),v=Math.abs(b-c),Y=Math.abs(u-v),W=Math.abs(Y-Math.abs(v-Math.abs(c-d)));
  const p=(a&1)|((u&1)<<1)|((Y&1)<<2)|((W&1)<<3);
  w[p]=Math.max(w[p],direct(a,b,c,d));
 }
 if(four(A,G,C,D)!==Math.max(...w))throw Error([A,G,C,D]);
 for(let p=0;p<16;p++)if(four(A,G,C,D,p)!==w[p])throw Error([A,G,C,D,p]);
 n+=17;
}
if(n!==111537)throw Error(n);
```
