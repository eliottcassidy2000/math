# Exact named-contact test for one more Mondrian lift bit

Use the pinned 24-piece diagram and its [raw Smith lift fiber](https://github.com/eliottcassidy2000/math/blob/bde60c57b5dd8b4d38af818bdd48a23318dba4cc/research/mondrian-24-raw-smith-group-and-lift-survival.md). At every K≥16 assume the contact vector already passes the area equations modulo 2^K. One read gives a whole named contact residue modulo 2^K, not a bit or a linear combination. The question is whether this residue vector extends one more bit, not how to find an extension.

**Exactly 16 distinct contacts are necessary and sufficient.** There are ten minimum banks. Four identify the input residue; the other six do not. Four of those six leave exactly 256 possibilities for every observed transcript, and two leave exactly 512, all with the same survival answer. A single arbitrary flagged erasure is impossible if a named contact cannot be read twice: fourteen contacts are individually indispensable, even with all other contacts supplied. The clean adaptive worst case is also 16.

For a 512-way bank, read everything except width contacts 768, 2048, 5376, 7168 and 12663, and height contacts 3282 and 10450 (height labels are the full-height drawing coordinates; the equations use half-height).

## Why the hidden coordinates can be ignored

Translate by the published vector. Write J for the nonsingular 23×23 integer area Jacobian (omit one redundant tile row) and K for the precision. A vector y with Jy=0 mod 2^K survives exactly when Jy/2^K mod 2 lies in I=im(J mod 2): the lift changes y by 2^K t. The dimension of I is seven.

For a set O of omitted contacts, write L_O for the 2-adically saturated span of the corresponding columns J_O in Z_2^23. The same-report differences are exactly the kernel of J_O mod 2^K. Their obstruction values are the entire reduction of L_O modulo two, before taking the quotient by I. Indeed y supported in O gives Jy/2^K in L_O; conversely b in L_O has a unique coefficient vector supported in O with denominators dividing 2^12 over Z_2, because 2^12 J^{-1} is integral there. Multiply by 2^K and reduce the resulting coefficient vector; changing integer representatives changes the obstruction only by I. The exact test is therefore L_O mod 2 contained in I. If it fails, the published vector and an unsalvageable translate agree on every read.

Saturation is primitive, so the dimension of this reduction is |O|. This proves |O|≤7 for every correct bank, including the bank along the published vector's branch of any adaptive tree. Seven independent columns of J mod 2 can always be omitted, so 16 is attainable. The fiber of a bank has size 2 raised to the sum of the Smith exponents of J_O, since K≥16. An individually bad column gives a one-contact ambiguity with the published input; erasing that contact ruins even the complete contact list.

## Exact census

Scan all 245157 seven-contact omitted sets. The four independent reductions work and are injective. For each of the other sets, successively extract a least-valuation pivot column, divide it by that power of two to get a primitive column, and eliminate its pivot coordinate in the other columns by local integral column operations. The primitive reductions span L_O mod 2: they are independent using the ordered pivot rows, and this unit-minor frame is already saturated. Checking these reductions against I leaves six banks, four with one exponent 8 and two with one exponent 9; all their other exponents vanish. A 16-bit modulus is enough for this elimination because no submatrix J_O has exponent above 12, by the bound on J^{-1}. No lift samples or search cutoff in K are involved.

Three distinct repository mechanisms suggest this test: the [Ferrers marked-cell erasure](https://github.com/eliottcassidy2000/math/commit/d3951ade277d01ff61f27632478e768d9742725e) motivates keeping the erased physical address; the [circular Pascal Smith compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/circular-pascal-staircase-boundary-smith-compression.md) distinguishes ordinary kernels from saturated obstruction directions; and the [clock slit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clock-seam-slit-versus-split-erasure.md) distinguishes losing a marked coordinate from losing any information about the target.

```js

function raw(){
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const xs=vertices(V).slice(1,-1),ys=vertices(H).slice(1,-1);
function row(i){
 const [x,u]=V[i],[y,v]=H[i];
 return [...xs.map(k=>((u===k)-(x===k))*(v-y)/2),...ys.map(k=>((v===k)-(y===k))*(u-x))].map(BigInt);
}
return {xs,ys,M:Array.from({length:23},(_,i)=>row(i).map(Number))};}
function run(M) {
const n=23,B=65535;
const p2=x=>31-Math.clz32(x&-x), inv=new Int32Array(65536);
for(let a=1;a<=B;a+=2){let x=1;for(let s=0;s<4;s++)x=Math.imul(x,2-Math.imul(a,x))&B;inv[a]=x;}
const C=M[0].map((_,j)=>Int32Array.from(M,r=>r[j]&B));
const v=C.map(c=>c.reduce((m,x,i)=>m|((x&1)<<i),0));
const Z=new Int32Array(n);
const red=(x,Z)=>{while(x){let i=p2(x);if(!Z[i])break;x^=Z[i]}return x;};
const rank=V=>{let S=new Int32Array(n),s=0;for(let x of V){x=red(x,S);if(x){S[p2(x)]=x;s++;}}return s;};
for(let x of v){x=red(x,Z);if(x)Z[p2(x)]=x;}
function sat(O) {
 const a=O.map(j=>C[j].slice());let ex=[];
 for(let k=0;k<a.length;k++){
  let d=16,J=-1,L=-1;
  for(let j=k;j<a.length&&d;j++)for(let i=0;i<n&&d;i++){const x=a[j][i];if(x&&p2(x)<d){d=p2(x);J=j;L=i;}}
  if(J<0)throw Error('precision');
  [a[k],a[J]]=[a[J],a[k]];
  let W=a[k];if(red(W.reduce((m,x,i)=>m|((x>>d&1)<<i),0),Z))return null;
  ex.push(d);
  const z=inv[W[L]>>d];
  for(let j=k+1;j<a.length;j++){const t=Math.imul(a[j][L]>>d,z)&B;for(let i=0;i<n;i++)a[j][i]=(a[j][i]-Math.imul(t,W[i]))&B;}
 }return ex;
}
let hist={},aliases=0,distinct=0,visit=0,best=null,first=null;
function go(O,j){
 if(O.length===7){visit++;let d=rank(O.map(j=>v[j]));if(d===7){distinct++;if(!first)first=O.slice();return;}
 const e=sat(O);if(e){aliases++;const h=e.join();hist[h]=(hist[h]??0)+1;if(!best||e.reduce((s,t)=>s+t,0)>best[1].reduce((s,t)=>s+t,0))best=[O.slice(),e];}return;}
 for(;j<=n-7+O.length;j++){O.push(j);go(O,j+1);O.pop();}
}go([],0);
return {v,visit,distinct,aliases,hist,best,first, singles:C.map((_,j)=>sat([j]))}
}
const {M}=raw(), a=run(M);
if(a.visit!==245157||a.distinct!==4||a.aliases!==6||a.hist["0,0,0,0,0,0,8"]!==4||a.hist["0,0,0,0,0,0,9"]!==2||
 String(a.best[0])!=="0,1,5,7,10,15,20"||a.singles.filter(x=>x===null).length!==14)throw Error("certificate");
```
