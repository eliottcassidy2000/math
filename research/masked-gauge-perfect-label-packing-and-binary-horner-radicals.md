# Perfect label packing forces every radical degree with a logarithmic alphabet

[Euler's four-occurrence chain](https://github.com/eliottcassidy2000/math/blob/dd25a3fd7541fb6d366c0f679348223948fc47e6/research/masked-binary-gauge-four-occurrence-radical-chain.md) reduces the number of special edges per link. The remaining greedy factor of two is unnecessary. Moreover the same packing programs **any integer degree m≥2**, rather than just a cubic cascade: a feasible partially observed binary gauge with all observed weights 1 or 2 forces the value 2^(1/m) on an alphabet of size Θ(log m), and the smallest possible solution field has degree exactly m.

## Pack each label into a block of four edges

Use an alphabet A=F₂ × F_(2^h) × F₂² with h≥2, so N=8·2^h. Label a block in the zero half by i∈F_(2^h). Assign its four vertices (0,i,j), j∈F₂², to (1,T(i),j), where T is multiplication by any element other than 0 or 1. The common edge displacement for this block is s_i=(1,i+T(i),0). T and I+T are invertible, so the endpoints are disjoint over all blocks and every block has a distinct named increment. This is a complete mapping on the quotient labels, not just an asymptotic matching argument.

Any finite list of signed relations can be wired if each nonzero row uses an even number of occurrences and no label is used more than four times in total. Assign each occurrence one of its block's edges; orient its observed edge to give the desired sign under traversal. Traverse successive special edges alternating the starting half, joining each to the next with a base edge inside its ending half. A row closes because its occurrence count is even. All endpoints used in all cycles are distinct. Observe both orientations of every base edge to pin its weight to one, and only the intended orientation of special edges. This realizes exactly the listed label equations after base weights are removed, by the fundamental-cycle forest criterion. The fields may still vary from vertex to vertex.

Euler's cubic chain needs at most four occurrences of each label. Thus all N/8 labels work for N≥32. Its degree is 2·3^(N/8−1), improving the exponent constant to log(3)/8. This exhausts the vertex budget *for that disjoint fully alternating layout*, which uses 8r−4 vertices for r labels. We do not claim optimality among other masks or shared-cycle layouts.

## Binary Horner instructions give arbitrary m

Write m=(1 b_0 … b_(t−1))₂. Give the main labels weights X_0,…,X_t. Tie fresh operand copies Z_0,…,Z_(t−1) into a chain of equalities starting at X_0. At step i impose
```
 X_(i+1) = X_i² · Z_i       if b_i=1,
 X_(i+1) = X_i² · W_i       if b_i=0,
 W_i²=1                     for each such dummy W_i.
```
The dummy positive weight is one and is there only to give each update four signed occurrences. Each equality or pin uses two occurrences. Impose X_t²=4 by observing weight 2 on **both** positions of that terminal circuit (all other special weights are one). Then X_t=2, the recurrence gives X_t=X_0^m, and X_0=2^(1/m). Every label is used at most three times; the available four-edge blocks have spare capacity. The number of labels is at most 3t+1. Choose h≥2 with 2^h at least this number, yielding N≤16(3t+1). Every label weight and vertex potential lies in Q(2^(1/m)), and Eisenstein makes the degree m necessary. The [universal bound 3^N](masked-binary-gauge-multilabel-exponential-radical-depth.md) conversely forces N≥log_3 m. Thus Θ(log m) alphabet size holds for each m, not merely for a lucky sequence of degrees.

## Exact replay

Use a block-diagonal complete mapping in binary blocks of sizes 2 and 3. These are multiplication by a generator in the fields of orders 4 and 8. The code constructs the actual masks and checks them with integer logarithmic exponents in common denominator m for each 2≤m≤256.
```js
function T(a,h){
 let j=0,t=0;
 if(h&1){let z=a&7;t=((z<<1)&7)^((z&4)?3:0);j=3;}
 for(;j<h;j+=2){let z=(a>>j)&3;t|=(((z<<1)&3)^((z&2)?3:0))<<j;}
 return t;
}
function instance(m){
 const bits=m.toString(2).slice(1).split("").map(Number),k=bits.length,den=BigInt(m);
 const log=[],rows=[],make=x=>{log.push(BigInt(x));return log.length-1;};
 const x=[make(1)],z=bits.map(()=>make(1));
 for(let i=0;i<k;i++)rows.push([[[i?z[i-1]:x[0],1],[z[i],-1]],0]);
 let a=1;
 for(let i=0;i<k;i++){
  let b=z[i];if(!bits[i]){b=make(0);rows.push([[[b,1],[b,1]],0]);}
  a=2*a+bits[i];x.push(make(a));
  rows.push([[[x[i+1],1],[x[i],-1],[x[i],-1],[b,-1]],0]);
 }
 rows.push([[[x[k],1],[x[k],1]],2]);
 let h=2;while((1<<h)<log.length)h++;
 const half=1<<h+2,N=2*half,used=log.map(()=>0),actual=new Set,pot=new Map,M=new Map;
 const label=i=>half|((i^T(i,h))<<2);
 if(new Set(log.map((_,i)=>label(i))).size!==log.length)throw Error('label');
 const weights=new Map(log.map((w,i)=>[label(i),w]));
 const add=(x,z,b)=>{let key=x+":"+z;if(M.has(key)&&M.get(key)!==b)throw Error("duplicate");M.set(key,b);};
 for(const [row,rhs] of rows){
  const a=row.map(([i,s],j)=>{
   const v=used[i]++;if(v>=4)throw Error("block");
   const x=i*4+v, y=half+T(i,h)*4+v;
   if(x>=N||y>=N||actual.has(x)||actual.has(y))throw Error("packing");actual.add(x);actual.add(y);
   return j&1?[y,x,s]:[x,y,s];
  });
  pot.set(a[0][0],0n);
  for(let j=0;j<a.length;j++){
   const [x,y,s]=a[j],z=a[(j+1)%a.length][0], b=j<rhs?1:0;
   if(s>0)add(x,y,b);else add(y,x,-b);
   if(y===z||(y^z)>=half)throw Error("base");add(y,z,0);add(z,y,0);
   const w=pot.get(x)+BigInt(s)*(weights.get(x^y)-BigInt(b)*den);
   pot.set(y,w);
   if(pot.has(z)&&pot.get(z)!==w)throw Error("closure");
   pot.set(z,w);
  }
 }
 for(const [key,b] of M){let [x,y]=key.split(":").map(Number);if((weights.get(x^y)??0n)+pot.get(x)-pot.get(y)!==BigInt(b)*den)throw Error("gauge");}
 if(weights.get(label(x[0]))!==1n||weights.get(label(x[k]))!==BigInt(m)||N>16*(3*k+1))throw Error("size or output");
}
for(let m=2;m<=256;m++)instance(m);
```

The rectangles here are observed incidence cells. Unobserved entries are not set to zero and no full Cayley support claim, height bound, or prime-gap law is implied.
