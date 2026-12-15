# Moving fourth-defect quotients do not complete a Frobenius cycle

Use the actual marked-defect chart of the [mod-25 quotient census](https://github.com/eliottcassidy2000/math/blob/d696f687bb4686f1e8837721bdb785adbf423ee9/research/project11_actual_moving_fourth_defect_quotient_mod25.md), not the quadratic residue surrogate. The [quaternary example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c3d3ac5d58c260d89d5e96c11ec251c1fc3fcaf4/notes/project11-f4-optimal-bank-frobenius-stable-orbit-without-involution.md) has a semilinear comparison but no descent involution. The present obstruction is earlier: **the chart loses actual quotient words before there is a cycle to compose.**

Let R=(Z/25)[Y]/(Y^5−Y−1). Its lifted Frobenius is substitution by the unique root S congruent to Y+1 mod 5. One correction S←S+f(S), with f(Y)=Y^5−Y−1, gives
```
S = 1 + 6Y + 10Y² + 10Y³ + 5Y⁴ (mod 25).
```
The derivative is −1 mod 5, proving uniqueness of the lift. Five substitutions reduce to Y mod 5 and still give a root; the same uniqueness proves exact order five. Replacing the substitution by Y+1 at precision 25 does not preserve the relation.

**Exact census.** Each of the 2,500 mixed actual quotients lies in an ambient five-cycle, but a cycle meets the actual chart in at most three words. There are respectively 1,100, 400, and 200 ambient cycles with one, two, and three actual words. For each fixed nonzero separation e−d mod 5, there are 625 starting actual quotients, 125 with two consecutive visits, 25 with three, and none with four. This rules out a full cycle for all mixed quotients at precision 25, hence at every higher precision on any compatible lifts, including the 250 formerly called persistent at the next digit.

**Where the failure lives.** In a fixed initial residue type (d,e), write a lift z=u+5x. At stage j its digit is affine in x because substitution is Z/25-linear. Actual membership asks whether that digit lies in a known affine three-plane. Pull its two equations back to x over F5. Consecutive prefixes of length 1,2,3,4 have coefficient ranks 2,3,3,3. The augmented rank stays equal through two stages. At three stages it jumps to four except at exactly one initial d for each nonzero separation 1,2,3,4: respectively d=2,4,1,3. At the fourth stage it is always four. Thus even the obstruction at the last possible continuation is an **affine offset** rather than another independent linear direction.

At the separate persistence-of-fiber level the unordered pairs from the mod-125 census are {01,02,04,23,24}. Frobenius translates (d,e) to (d+1,e+1). The persistent types occupy three of five cyclic-distance-one edges and two of five distance-two edges, not an entire translation orbit. So chart membership and same-size fibers are distinct requirements. Neither failure rules out extending the chart or composing a comparison after changing its framing; no Lean pivot or absolute-base claim follows.

## Replay

Append the block to the [pinned actual-defect replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3fbfce773c3233f48a6f62531d9164a7d375e071/replay/degree60-actual-fourth-residual-second-digit.cjs). It checks the whole census and recomputes the affine rank profiles without guessing from the mod-five quotient graph.

```js

let S=V(1,1),x=V(1);for(let i=0;i<5;i++)x=mul(x,S);S=add(S,add(x,scale(add(S,V(1),25),-1,25),25),25);
function inv(e){let i=V(1),v=e;for(let n=3123;n;n>>=1,v=mul(v,v,5))if(n&1)i=mul(i,v,5);i=mul(i,add(V(2),scale(mul(e,i),-1)));if(!eq(mul(e,i),V(1)))throw Error("inverse");return i;}
const U=[...new Map(entries.map(a=>[a.e.join(),{d:a.b%5,v:a.e,i:inv(a.e)}])).values()];
const B=new Map();for(const a of U)for(const b of U)if(a.d!==b.d){let z=mul(a.v,b.i); B.set(z.join(),[a.d,b.d]);}
let step=[[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0]], orbit={},seen=new Set(),example=null;
for(const [key,[d,e]] of B){let x=key.split(",").map(Number),word=[], mask=0;
 for(let j=0;j<5;j++){word.push(x.join());if(B.has(x.join())) mask|=1<<j; x=ev(x,S);}
 if(x.join()!==key)throw Error("order-five");
 let t=mod(e-d,5);for(let j=1;j<=5;j++){const m=(1<<j)-1;if((mask&m)===m)step[t][j-1]++;}
 if(!seen.has(key)){for(const x of word)seen.add(x);let h=word.filter(x=>B.has(x)).length;orbit[h]=(orbit[h]??0)+1;}
 if(!example&&(mask&7)===7)example=word.map(w=>[w,B.get(w)??null]);
}
if(String(S)!=="1,6,10,10,5" || B.size!==2500 || step.slice(1).some(x=>String(x)!=="625,125,25,0,0") || orbit[1]!==1100 || orbit[2]!==400 || orbit[3]!==200 || Object.keys(orbit).length!==3)throw Error("orbit counts");
console.log({S,step,orbit,example});

const ds=[0,1,2,3,4],D=Array.from({length:3125},(_,n)=>ds.map(i=>Math.floor(n/5**i)%5)),dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0),5);
function rank(A){A=A.map(x=>x.slice());let r=0;for(let c=0;c<A[0].length&&r<A.length;c++){let j=A.findIndex((v,i)=>i>=r&&v[c]);if(j<0)continue;[A[r],A[j]]=[A[j],A[r]];let b=ds.find(x=>mod(x*A[r][c],5)===1);A[r]=A[r].map(x=>mod(x*b,5)); for(let k=r+1;k<A.length;k++){let v=A[k][c];A[k]=A[k].map((x,i)=>mod(x-v*A[r][i],5));}r++;}return r;}
const banks=Array.from({length:5},()=>Array.from({length:5},()=>[]));
for(const [k,[d,e]] of B)banks[d][e].push(k.split(",").map(Number));
const result=[];
for(let t=1;t<5;t++){
 let table=[], example=[];
 for(let d=0;d<5;d++){let eqs=[],ans=[];
 const e=mod(d+t,5), u=banks[d][e][0].map(x=>x%5);
 const basis=ds.map(i=>V(...ds.map(j=>+(i===j))));
 let z=u,b=basis;
 for(let k=0;k<5;k++){
  const L=banks[(d+k)%5][(e+k)%5],c=L[0];
  const W=L.map(v=>v.map((x,i)=>mod((x-c[i])/5,5)));
  const normals=D.filter(y=>W.every(v=>dot(v,y)===0));
  const p=normals.find(y=>y.some(Boolean)),q=normals.find(y=>!ds.some(s=>eq(y,scale(p,s,5))));
  const offset=c.map((x,i)=>mod((x-z[i])/5,5));
  for(const n of [p,q])eqs.push([...b.map(v=>dot(n,v)),dot(n,offset)]);
  ans.push([rank(eqs.map(x=>x.slice(0,5))),rank(eqs)]);
  z=ev(z,S,25);b=b.map(v=>ev(v,S,5));
 }
 if(d===0)example=eqs.slice(0,8);
 table.push(ans.map(x=>x.join("/")).join(","));
 }
 result.push({t,table,example});
}
const goodStarts=[2,4,1,3];
for(const {t,table} of result)for(let d=0;d<5;d++){
 const mid=d===goodStarts[t-1]?"3/3":"3/4";
 if(table[d]!==["2/2","3/3",mid,"3/4","3/4"].join(","))throw Error("affine ranks");
}
console.log(result);
```
