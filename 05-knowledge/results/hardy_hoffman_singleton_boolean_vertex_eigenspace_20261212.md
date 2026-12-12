# The 50 physical vertices are all the binary solutions of one local switch equation

For the [350-state Hoffman–Singleton matching switch graph](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f), let $W$ be its uncolored adjacency. Exactly 50 binary vectors solve
$$
 Wc=6\,1-5c.
$$
They are precisely the indicators of the states containing each physical vertex. Two different solution supports intersect in 20 states if their physical vertices are adjacent, and in 60 states otherwise. Thus this local switch-count equation reconstructs the parent graph **directly on its vertices**, without recovering edge colors, enumerating 20-cliques, or using the line graph in the decoder. The classification is a finite exact search.

## Why only 22 input bits have to be tried

[Hadamard's incidence equation](https://github.com/eliottcassidy2000/math/commit/a181f6b95f1d9a7be99e6115c7be2a2e50a05f55) shows that each physical vertex indicator solves the displayed affine equation. The constant vector is in their span because each state contains exactly 20 endpoints. The $-5$ eigenspace has dimension 21, so the real linear span of the all-ones vector and that eigenspace has dimension 22.

Let $C$ be the $350\times 50$ state-by-vertex incidence matrix. Its modular rank at 101 is 22 (the replay selects a nonsingular 22-by-22 minor). Therefore its rational column span equals the whole 22-dimensional space just described. Choose the 22 state rows and 22 physical vertex columns of that minor. Inverting over the rationals gives a map from the chosen 22 values of any candidate vector to all 350 values. The rational map reduces correctly mod 101: its denominators divide the determinant of the chosen minor, which is prime to 101. This reduction is used only as a necessary gate; all survivors are checked against the original affine equation over the integers.

Since the 22 chosen values are binary, there are exactly $2^{22}=4{,}194{,}304$ inputs to try. Gray-code updates of 24 modular linear forms leave 33,810 assignments; enforcing binary residues at every coordinate leaves 102; the exact equation leaves 50, all distinct original columns. The final intersection check runs over all 1,225 unordered original vertex pairs. It finds 175 pairs of size 20 and 1,050 of size 60, split exactly by adjacency.

All graph claims here refer to the actual Hoffman–Singleton example, not a hypothetical degree-57 Moore graph. The search uses a labeled realization to certify the Boolean classification; the final decoder itself refers only to uncolored switch adjacency and solution intersections.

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
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}
const p=101, norm=x=>(x%p+p)%p, inv=x=>{for(let j=1;j<p;j++)if(norm(x*j)===1)return j;throw Error('inverse')};
const C=M.map(([,v])=>Array.from({length:50},(_,i)=>Number(v>>BigInt(i)&1n)));
const piv=[],ref=[],ix=[];
for(let i=0;i<C.length;i++){
 const v=C[i].slice();
 for(let k=0;k<piv.length;k++){const b=v[piv[k]];if(b)for(let j=0;j<50;j++)v[j]=norm(v[j]-b*ref[k][j]);}
 const a=v.findIndex(x=>x!==0);if(a>=0){const b=inv(v[a]);ix.push(i);piv.push(a);ref.push(v.map(x=>norm(x*b)));}
}
if(ix.length!==22)throw Error('basis rank');
const nB=22,X=ix.map((i,j)=>[...piv.map(k=>C[i][k]),...ix.map((_,k)=>+(k===j))]);
for(let j=0;j<nB;j++){
 let i=j;while(i<nB&&!X[i][j])i++;if(i>=nB)throw Error('rank');
 [X[i],X[j]]=[X[j],X[i]];
 const b=inv(X[j][j]);X[j]=X[j].map(x=>norm(x*b));
 for(let i=0;i<nB;i++)if(i!==j){const b=X[i][j];X[i]=X[i].map((x,k)=>norm(x-b*X[j][k]));}
}
const P=C.map(v=>ix.map((_,a)=>norm(piv.reduce((s,k,j)=>s+v[k]*X[j][nB+a],0))));
const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[j]:[]));
if(sw.some(a=>a.length!==10))throw Error('switch degree');
if(P.some((r,i)=>C[i].some((c,j)=>norm(r.reduce((s,a,k)=>s+a*C[ix[k]][j],0))!==c)))throw Error('interpolation bound');
const tests=Array.from(P.keys()).filter(j=>!ix.includes(j)).sort((a,b)=>P[a].filter(Boolean).length-P[b].filter(Boolean).length).slice(0,24);
const val=tests.map(()=>0),sol=[],surv=[0,0],physical=new Set(Array.from({length:50},(_,j)=>C.map(v=>v[j]).join('')));
for(let t=0,m=0;t<1<<nB;t++){
 if(t){const bit=t&-t,b=31-Math.clz32(bit);m^=bit;
   const sign=(m&bit)?1:-1;
   for(let j=0;j<tests.length;j++){const a=val[j]+sign*P[tests[j]][b]; val[j]=a<0?a+101:a>=101?a-101:a;}
 }
 if(!val.every(x=>x<=1))continue;surv[0]++;
 const v=P.map(r=>{let s=0;for(let b=m;b;b&=b-1)s+=r[31-Math.clz32(b&-b)];return s%p});
 if(!v.every(x=>x<=1))continue;surv[1]++;
 if(v.every((a,i)=>sw[i].reduce((s,j)=>s+v[j],0)===6-5*a))sol.push(v.join(''));
}
const dist={};
for(let i=0;i<50;i++)for(let j=i+1;j<50;j++){
 const a=C.reduce((s,r)=>s+r[i]*r[j],0),k=+(H[i].includes(j))+','+a;dist[k]=(dist[k]??0)+1;
}
console.log({checks:1<<nB,surv,sol:sol.length,physical:sol.filter(x=>physical.has(x)).length,dist});
if(sol.length!==50||sol.some(x=>!physical.has(x))||dist['1,20']!==175||dist['0,60']!==1050)throw Error('Boolean classification');
```
