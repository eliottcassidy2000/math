# Modulus four: exact fixed read budgets at every distance divisible by four

The [fractional spectrum](https://github.com/eliottcassidy2000/math/blob/942a70ceb99311dba69fb810c119c4c1abb5841f/research/heraclitus-gilbreath-four-mask-fixed-modulus-all-distance-spectrum.md) gives slope 7/4 and a block of distance 48, while the [integer audit](https://github.com/eliottcassidy2000/abstract-structures/blob/7fd0f3921b33e46bdbc343cae0d20349a65b77a0/concepts/exact-vs-noisy-traces/gilbreath-mask-integral-distance-spectrum-mod-twelve.md) left modulus four unresolved. At distance D divisible by 4 the exact number is
    7D/4 + (0 if 24 divides D, otherwise 1).
Thus the 42-read distance-24 block is the first exact fractional block. This result makes no claim yet when D is not divisible by four.

## A symmetric equality certificate

Two row families suffice for lower bounds after promoting weaker rows: P_S reads parity of the mask on a guard S, using address 14, and T_S reads min(2, number selected in S), using address 13. Every original row mod 4 has one of those partitions or is weakened by one of them. In detail the clipped active factors are all congruent mod 4: 1 gives a constant, 3 gives parity, 2 gives the three-level count, and 0 gives OR coarser than the three-level count. Multiplicities are unrestricted. Constant readings can also be replaced.

For an unordered pair of masks use the class (b,l,r), where b is the size of their intersection and l<=r are the sizes of the two differences. Assign each pair in classes 201,011,012,022 respectively the weights 2,4,2,4; all other weights are zero. The total weight is 84. The separation weights of a row at guard sizes 1,2,3,4 are
    T: 48,48,48,24
    P: 48,40,48,48.
The bound 48 n >= 84 D follows. Equality forces every weighted pair to attain exactly D, no P row with a two-site guard, and no T row with all four sites.

With singleton P and T identified, the resulting 19 column types have rank 18 on the 33 weighted pairs. The solution at equality is therefore this explicit one-parameter family, with coefficients per guard:
    T singleton: u-D/12
    T pair:      D/6
    T triple:    D/4-2u
    P triple:    u
    P full:      D/12.
To verify the parametrization, the replay below checks the rank by reduction modulo 101 and checks one particular solution and a nonzero null vector over the integers. A pair of masks with class 301 must be separated at least D times. Its separation count in this family is D/2+4u, so u>=D/8. Nonnegativity of every T triple coefficient gives u<=D/8. Equality now requires both D/12 and D/8 to be integers, i.e. 24|D. With D=24 choose u=3; the resulting block separates *all* pairs, not just the weighted ones.

The other five multiples of four modulo 24 attain one above the lower bound using the small banks in the replay. Repeat the distance-24 block and concatenate one residue bank. This is an abstract fixed-query coding law.

```js
const pc=x=>x.toString(2).replace(/0/g,"").length;
const pairs=[];
for(let a=0;a<16;a++)for(let b=a+1;b<16;b++){
 let l=pc(a&~b),r=pc(b&~a);
 pairs.push([a,b,""+pc(a&b)+Math.min(l,r)+Math.max(l,r)]);
}
const wt={"201":2,"011":4,"012":2,"022":4};
const split=([s,g],[a,b])=>{
 const f=x=>s===14?pc(x&g)%2:Math.min(2,pc(x&g));
 return +(f(a)!==f(b));
};
let cols=[];
for(let s of [13,14])for(let g=1;g<16;g++){
 let w=pairs.reduce((v,p)=>v+(wt[p[2]]||0)*split([s,g],p),0);
 if(w!==((s===13&&pc(g)===4)?24:(s===14&&pc(g)===2)?40:48))
   throw Error('witness weight');
 if(w===48 && !(s===14&&pc(g)===1))cols.push([s,g]);
}
if(cols.length!==19||pairs.reduce((v,p)=>v+(wt[p[2]]||0),0)!==84)throw Error('dimensions');
const active=pairs.filter(p=>wt[p[2]]);
const M=active.map(p=>cols.map(r=>split(r,p)));
const mod=x=>(x%101+101)%101;
let rank=0;
for(let j=0;j<cols.length;j++){
 let i=M.findIndex((r,k)=>k>=rank&&r[j]);if(i<0)continue;
 [M[i],M[rank]]=[M[rank],M[i]];
 let inv=1;while(mod(inv*M[rank][j])!==1)inv++;
 M[rank]=M[rank].map(x=>mod(x*inv));
 for(let k=rank+1;k<M.length;k++){
   const q=M[k][j];M[k]=M[k].map((x,c)=>mod(x-q*M[rank][c]));
 }
 rank++;
}
if(rank!==18)throw Error('rank');
const eq=cols.map(([s,g])=>[s,g,s===13?[0,1,4,0][pc(g)]:
                                      pc(g)===3?3:2]);
const nud=(s,g)=>s===13?[0,1,0,-2][pc(g)]:pc(g)===3?1:0;
for(const p of active){
 if(eq.reduce((z,[s,g,w])=>z+w*split([s,g],p),0)!==24||
    cols.reduce((z,[s,g])=>z+nud(s,g)*split([s,g],p),0)!==0)
   throw Error('family');
}
const witness=pairs.find(p=>p[2]==="301");
if(eq.reduce((z,[s,g,w])=>z+w*split([s,g],witness),0)!==24||
   cols.reduce((z,[s,g])=>z+nud(s,g)*split([s,g],witness),0)!==4)
 throw Error('additional pair');
const expand=A=>A.map(([s,g])=>[s,g,1]);
const residues={
4:expand([[15,4],[15,2],[15,1],[15,8],[14,11],[14,13],[14,7],[14,14]]
 .map(([s,g])=>[s===15?13:s,g])),
8:expand([[13,4],[13,2],[13,1],[13,8],[13,9],[13,5],[13,3],[13,10],[13,6],[13,12],[14,11],[14,7],[14,13],[14,14],[14,15]]),
12:[[13,2,1],[13,3,2],[13,4,1],[13,5,2],[13,6,2],[13,9,3],[13,10,2],[13,12,2],[14,1,1],[14,7,1],[14,11,1],[14,13,1],[14,14,2],[14,15,1]],
16:[[13,1,1],[13,2,1],[13,3,3],[13,5,2],[13,6,2],[13,9,2],[13,10,2],[13,12,2],[14,4,1],[14,6,1],[14,7,2],[14,8,1],[14,10,1],[14,11,2],[14,13,2],[14,14,2],[14,15,2]],
20:[[13,1,1],[13,2,1],[13,3,4],[13,4,1],[13,5,4],[13,6,3],[13,8,1],[13,9,4],[13,10,3],[13,12,3],[14,7,2],[14,11,2],[14,13,2],[14,14,3],[14,15,2]],
24:eq
};
for(const [d,bank] of Object.entries(residues)){
 if(bank.reduce((z,[s,g,w])=>z+w,0)!==7*d/4+(d==24?0:1))throw Error('length');
 for(const p of pairs)
  if(bank.reduce((z,[s,g,w])=>z+w*split([s,g],p),0)<d)
    throw Error('distance '+d);
}
```
