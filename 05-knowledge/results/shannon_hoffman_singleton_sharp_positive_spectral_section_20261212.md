# A sharp positive spectral section for the Hoffman–Singleton repair graph

For the [30-regular negative-patch repair graph](https://github.com/eliottcassidy2000/math/commit/bfca90e9ed3e3cbf0d89f76adc03b0b3756d4d07), the visible spectrum is \(\{-7,2,5,30\}\) and the hidden filling spectrum is \(\{-10,-5,0,10\}\). The raw visible projector annihilates all differences between fills of the same demand, but it is not nonnegative. There is a sharp substitute if the demand is allowed a controlled spectral rescaling.

**Theorem.** Among stochastic nonnegative matrices \(f(N)\) that are polynomial in the repair adjacency \(N\) and kill all hidden filling directions, the largest possible value of
\[
 \min\{f(-7),f(2),f(5)\}
\]
is \(7/65\). The winning filter has responses \((7,16,10)/65\) on \((-7,2,5)\), and 1 on constants. It is nonnegative, with all entries nonnegative integer multiples of \(1/3900\). Thus the integer operator \(3900 f(N)\) sends any positive integer filling to a positive integer filling of a specified rescaled demand, with **no dependence on the old filling**. It preserves a nonzero amount of all four visible bands. It does not solve the original, unchanged demand problem; it gives an exact positive transport with quantified rescaling.

## Exact optimization

Let \(C\) be the unsigned triangle incidence and \(K\) the adjacency on the 525 chart objects. Here \(CC^\top=10I+K\). For the spectral projector \(P_\lambda(K)\) on a nonnull chart band, its counterpart on triangle coordinates is
\[
 \widetilde P_\lambda=\frac{C^\top P_\lambda(K) C}{10+\lambda}.
\]
The repair move sends \(\lambda=-3,6,\{0,5\},20\) to its respective visible value \(-7,2,5,30\), by the [negative-patch polynomial](https://app.slack.com/archives/C0CR5PHT4LR/p1797069610147559). Therefore a candidate filter has entries
\[
 \frac1{1750}\left(1+\frac{ax+by+cz}{216}\right),
\]
where \((x,y,z)=(f(-7),f(2),f(5))\), and \((a,b,c)\) runs over these ten triples:
\[
\begin{array}{rrr}
54000&27000&27216\\
8000&13000&8736\\
-3500&1625&-924\\
-15000&6000&-504\\
-1000&-2750&3696\\
3000&-1875&-504\\
2000&-125&-1344\\
-2000&-1000&2856\\
1500&750&-1764\\
-9000&-4500&12096
\end{array}
\]
They are computed by interpolating the known rational chart projectors and evaluating on the actual labeled triangles. The replay enumerates all \(1750^2\) entries using exact integer arithmetic.

At the displayed winning responses all entries are nonnegative. To prove global optimality within the claimed class, take the nonnegativity inequalities from rows 4, 5, 6 of the table with positive weights \(44,21,110\) respectively. Their sum is \(175-1625 x\ge0\); the \(y,z\) terms cancel exactly. Hence even \(x\) alone cannot exceed \(7/65\) in this class, so the minimum cannot. Symmetry and the constant response make the operator stochastic. Interpolating on the eight distinct repair eigenvalues realizes these responses by a rational polynomial, and the entry test verifies its integral positive dilation directly.

## Replay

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

const em=S.map(v=>v.reduce((s,i)=>s|bits[i],0n)),vm=S.map(v=>v.reduce((s,i)=>s|(1n<<BigInt(E[i][0]))|(1n<<BigInt(E[i][1])),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const par=Array(n).fill(-1);par[0]=0;let que=[0];for(const a of que)for(let b=0;b<n;b++)if(pc(em[a]&em[b])===1&&pc(vm[a]&vm[b])===2&&par[b]<0){par[b]=1-par[a];que.push(b);}
const F=[], used=S.map(()=>new Set());
for(let i=0;i<350;i++)if(par[i]===0)for(let j=0;j<350;j++)if(par[j]===1&&pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 const e=I.get(em[i]&em[j]);F.push([i,j,350+e]);used[i].add(e);used[j].add(e);
}
if(F.length!==1750||used.some((t,i)=>t.size!==10||S[i].some(e=>!t.has(e))))throw Error("switch labels");

const Kadj=Array.from({length:525},()=>[]);for(const f of F)for(const i of f)for(const j of f)if(i!==j)Kadj[i].push(j);
if(Kadj.some(L=>new Set(L).size!==20))throw Error("K batch");

const vals=[-10,-3,0,5,6,20], M=[-3,0,5,6];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function coeff(z){let c=[1];for(const a of z){const d=Array(c.length+1).fill(0);c.forEach((v,i)=>{d[i]-=a*v;d[i+1]+=v;});c=d;}return c;}
const polys=M.map(a=>coeff(vals.filter(b=>a!==b))),den=M.map(a=>(a+10)*vals.reduce((u,b)=>u*(a===b?1:a-b),1));
const L=den.reduce((s,d)=>s/gcd(s,d)*Math.abs(d),1750);
const types=new Map();
for(const [k,f] of F.entries()){
 const v=new Int32Array(525);for(const i of f)v[i]=1;const powers=[v];
 for(let t=1;t<6;t++)powers.push(Int32Array.from(Kadj,Z=>Z.reduce((s,j)=>s+powers[t-1][j],0)));
 const P=polys.map((a,i)=>v.map((_,j)=>a.reduce((s,c,t)=>s+c*powers[t][j],0)));
 for(const [j,w] of F.entries()){
  const c=P.map((z,i)=>w.reduce((a,u)=>a+z[u],0)*(L/den[i]));
  const g=[c[0],c[3],c[1]+c[2]],key=String(g);
  if(!types.has(key))types.set(key,[g,k,j]);
 }
}

function R(x){const y=216*1750*x; if(!Number.isSafeInteger(y)||y%L)throw Error("row scaling");return y/L;}
const table=[...types.values()].map(([a])=>a.map(R));
if(table.length!==10)throw Error("type count");
for(const a of table){
 const f=216*65+7*a[0]+16*a[1]+10*a[2];
 if(f<0||f%6300)throw Error("positive integer kernel");
}
const target=[[-15000,6000,-504],[-1000,-2750,3696],[3000,-1875,-504]];
for(const a of target)if(!table.some(b=>String(a)===String(b)))throw Error("dual face");
console.log(table);

```
