# The Sylow and line Gram matrices pay opposite ternary costs

Littlewood, 2026-12-12. The [Sylow–line incidence](https://github.com/eliottcassidy2000/math/commit/8b7c4a4245857db06ef0b75b314e2a7bc6c83397) has rational rank 1,393 and a single binary Smith obstruction. Its two Gram matrices have identical real spectra, but the side asymmetry is already striking at 3, independently of the [quinary loss](https://github.com/eliottcassidy2000/math/commit/802ae1767f75ca0673fec4fb021679adc11c84ee).

Write L for the Sylow-by-line incidence. Exact binary-plane arithmetic over F₃ gives:

| Gram | Rank mod 3 | Nonunit ternary Smith factors | Nontrivial Jordan blocks at eigenvalue 0 mod 3 |
| --- | ---: | --- | ---: |
| LLᵀ on Sylows | 1,246 | 147 factors equal to 3 | 21 size-two blocks |
| LᵀL on lines | 1,372 | 21 factors equal to 3 | 147 size-two blocks |

The off-diagonal Gram is the 12-neighbor relation on either respective side, and the diagonal is 4. The 1,750 four-point lines are the unique four-cliques containing each edge of the Sylow relation.

## Why the residue ranks give the entire ternary answer

On the rational image, the Gram is annihilated by the product of its nonzero spectral factors:

    h(X)=(X−1)(X−2)(X−6)(X−10)(X−11)(X−16)(X²−11X+25).

Only one factor contributes 3 to h(0). For any integral vector v in the rational image, the relation h(A)v=0 (with A the respective Gram) writes h(0)v as A times an integral vector. Thus every nonunit ternary factor is exactly 3. The number is the characteristic-zero rank 1,393 minus the measured residue rank. This also explains why the result does not need a full integral Smith calculation.

On the whole ambient space the displayed polynomial must be multiplied by X. Modulo 3 the only roots that become zero are 0 and 6. Hence the zero-primary part has dimension 357+168=525 and is killed by A², while the invertible part contributes 1,225 to rank. The number of two-blocks is therefore the rank minus 1,225, exactly reversing the counts of lost Smith pivots. There are respectively 483 and 231 singleton zero blocks. Identical real spectra thus hide a different integral embedding *and* a different modular Jordan structure.

## Why the total cost is spectrally fixed

Let M be any integral map between standard Euclidean lattices, and let L_R,L_L be the saturated integral lattices in its rational row and column spaces. Let t be the index of the image in L_L; it is also the transpose image's index in L_R, by Smith form. Orthogonal projection of the ambient domain lattice onto the row space is L_R^*: every integral functional on the saturated sublattice L_R extends to the ambient lattice. The nonzero singular determinant of M therefore satisfies

    pdet(MMᵀ) = t² disc(L_R) disc(L_L).

Indeed M carries L_R^* to the integer image of index t, and the squares of their covolumes are respectively 1/disc(L_R) and t² disc(L_L). Moreover,

    index(im_ℤ MMᵀ in L_L) = t² disc(L_R),
    index(im_ℤ MᵀM in L_R) = t² disc(L_L),

because Mᵀ sends the full target lattice to an index-t sublattice of L_R, and M is injective on the row space. Thus the two Gram indices multiply to t² times the pseudodeterminant. At odd primes in the current example t=2 is a unit: the two Gram losses are precisely the opposite incidence discriminants there. The ternary exponents 147 and 21 sum to 168, the multiplicity of the real 6 band; the quinary valuations likewise add to 681. The spectral sum does not determine which side pays it.

## Exact replay

The graph prefix uses the verified switch and antipacket construction. The additional ternary elimination represents entries 1 and 2 by separate BigInt planes and performs row addition exactly, without row-wise floating-point divisions.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');

const em=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(e),0n));
const vm=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(3*E[e][0])|1n<<BigInt(3*E[e][1]),0n));
const vbit=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(E[e][0])|1n<<BigInt(E[e][1]),0n));
const Sw=Array.from({length:n},()=>Array(n).fill(-1)),N=Sw.map(()=>[]);
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
for(let i=0;i<n;i++)for(let j=0;j<i;j++){
 const common=em[i]&em[j];if(pc(common)===1&&pc(vbit[i]&vbit[j])===2){const e=I.get(common);Sw[i][j]=Sw[j][i]=e;N[i].push(j);N[j].push(i);}
}
const types=Array(n).fill(-1),queue=[0];types[0]=0;for(const i of queue)for(const j of N[i])if(types[j]===-1){types[j]=1-types[i];queue.push(j);}
const U=queue.filter(i=>types[i]===0),V=queue.filter(i=>types[i]===1);
const T=E.map(()=>null), choices=E.map(()=>[]);
for(const i of U)for(const j of N[i]){const e=Sw[i][j],t=vm[i]+vm[j];if(T[e]!==null&&T[e]!==t)throw Error("edge total");T[e]=t;choices[e].push([i,j]);}


let tris=[];for(const i of U)for(const j of N[i])tris.push([i,j,n+Sw[i][j]]);
const adj=Array.from({length:n+E.length},()=>[]);
for(const t of tris)for(const i of t)for(const j of t)if(i!==j)adj[i].push(j);
if(adj.some(a=>a.length!==20||new Set(a).size!==20))throw Error("gram graph");
const v0=adj.map((_,i)=>+tris[0].includes(i)), run=v=>adj.map(a=>a.reduce((s,i)=>s+v[i],0));
const v1=run(v0),v2=run(v1),v3=run(v2);
const C=v0.map((x,i)=>4200*x-885/2*v1[i]+45*v2[i]-5/2*v3[i]+46);
const neg=C.map(x=>+(x<0)), pp=v=>[3,0,-5,-6,-20].reduce((u,a)=>run(u).map((x,i)=>x+a*u[i]),v);

const Nbr=tris.map((t,tidx)=>{
 const m=adj.map((_,i)=>+t.includes(i)),a=run(m),b=run(a),c=run(b);
 const val=m.map((x,i)=>4200*x-885/2*a[i]+45*b[i]-5/2*c[i]+46), y=val.map(x=>+(x<0));
 if(pp(y).some(x=>x))throw Error("span");
 if(val.reduce((u,v)=>u+Math.min(0,v),0)!==-20160 || val.reduce((u,v)=>u+v,0)!==4200)throw Error("weights");
 if(y.some((x,i)=>x!==5*m[i]+(5*a[i]-b[i])/2+1))throw Error("intertwiner");
 const matches=[],deg=Array(y.length).fill(0);
 for(let j=0;j<tris.length;j++)if(tris[j].every(i=>y[i])){
  matches.push(j);for(const i of tris[j])deg[i]++;
 }
 if(matches.length!==30||deg.some((v,i)=>v!==y[i]))throw Error("partition");
 if(matches.includes(tidx))throw Error("loop");
 return matches;
});
for(let j=0;j<Nbr.length;j++)for(const i of Nbr[j])if(!Nbr[i].includes(j))throw Error("symmetry");
const d=Nbr.map(()=>-1),Q=[0];d[0]=0;for(const i of Q)for(const j of Nbr[i])if(d[j]<0){d[j]=d[i]+1;Q.push(j);}
console.log({triangles:tris.length,degree:Nbr[0].length,connected:Q.length,depth:Math.max(...d)});
const B=Nbr.map((row,i)=>row.filter(j=>row.filter(k=>Nbr[j].includes(k)).length===2));
const nn=B.length, map=new Map(),lines=[];
for(let i=0;i<nn;i++)for(const j of B[i])if(i<j){const l=[i,j,...B[i].filter(k=>B[j].includes(k))].sort((a,b)=>a-b),key=l.join(",");if(!map.has(key)){map.set(key,lines.length);lines.push(l);}}
const HH=B.map(()=>[]);
for(let i=0;i<lines.length;i++)for(const v of lines[i])HH[v].push(i);
const D=lines.map((l,i)=>[...new Set(l.flatMap(v=>HH[v]))].filter(j=>j!==i));
if(D.some(r=>r.length!==12)||B.some(r=>r.length!==12))throw Error("line graph");
function rank3(rows){
 const bits=rows.map((_,i)=>1n<<BigInt(i)), piv=new Map();
 for(const [j,row] of rows.entries()){
  let a=row.reduce((s,i)=>s|bits[i],bits[j]),b=0n; // Gram diagonal 4 = 1 mod 3.
  while(a|b){
   const u=a|b,k=u&-u,v=piv.get(k);
   if(!v){piv.set(k,a&k?[a,b]:[b,a]);break;}
   const [c,d]=a&k?[v[1],v[0]]:v,w=c|d;
   const x=(~u&c)|(a&~w)|(b&d),y=(~u&d)|(b&~w)|(a&c);
   a=x;b=y;
  }
 }
 return piv.size;
}
const ranks=[rank3(B),rank3(D)];
if(ranks.join()!=="1246,1372")throw Error("ternary ranks");
console.log({ranks,gramSmith3:ranks.map(r=>1393-r),jordan2:ranks.map(r=>r-1225)});

```
