# Cyclic trace pencils at rank six and the complete bordered rank-three control

A [pure cyclic rotation remains open at rank six](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797825968885119) because the relative null composition is not the third kernel matching. [Twisted leg actions and transpositions are excluded there](https://github.com/eliottcassidy2000/math/blob/faf4c9fd208265e9922e5b47b1da5bb1bd19ca34/research/euler-rank-six-three-leg-no-twisted-transposition.md). Below are two separate controls: an exact sparse-family exclusion at rank six and a complete classification of the smallest useful bordered case.

## Rank six: no one- or two-orbit cyclic Frobenius trace pencil

Put all three legs in the same F₆₄ chart with modulus X^6+X+1, and write the cyclic tensor in the unique trace basis
```
Tr(Σ c_(i,j) x y^(2^i) z^(2^j)),   0≤i,j<6.
```
The basis is unique by trace nondegeneracy in x and uniqueness of the bilinearized polynomial in y,z. Rotation sends (i,j,c) to (−j,i−j,c^(2^(−j))) with exponents modulo six. There are eleven three-cycles and three fixed pairs. Of the fixed pairs, (0,0) takes any coefficient, while (2,4) and (4,2) take coefficients in F₄. This gives 76 binary parameters for the entire cyclic space. The sparse slice with support on at most **two of the fourteen rotation orbits** contains 762 single-orbit pencils and 266,499 two-orbit pencils. In the exhaustive rank test **none** had all nonzero slices rank five. The borders are not needed to reject any in this family. The theorem is coordinate-specific and does not exclude dense tensors or settle unrestricted cyclic existence.

## Rank three: every passing bordered tensor has one isotopy type

Normalize the first nonzero v slice to the 3×3 matrix diag(1,1,0) using independent changes in the other two legs. Enumerating the two other basis slices gives **9,216** normalised corank-one pencils, of which **672** pass both borders. With no normalization there are 294 possible first rank-two slices, hence 197,568 passing tensors. In normalized matrices encoded by three least-significant-first 3-bit rows, a representative is (17,96,135).

For this representative the leg-preserving autotopism group has order 24. Its orbit under the three independent GL(3,2) changes therefore has cardinality 168³/24=197,568, exhausting all passing tensors: **no rank-three asymmetric or cyclic-only border witness exists**. This does not contradict a cyclic chart in rank three. In fact all six requested leg permutations lift, with 24 lifts each. Over the two three-cycles together the return orders are 18 of order 3, 18 of order 6, and **12 of order 12**. An order-12 lift is a genuine twist of that *named lift* (its cube has order four and cannot become pure by base transport). The cyclic subgroup nevertheless admits an untwisted lift of order three. This gives an exact finite control for distinguishing “a twisted lift exists” from “no untwisted lift exists.” It is not a seven-probe witness.

The calculation of lift orders can avoid a search over triples of GL's. Once the map on the first leg and its leg-label permutation are prescribed, transport through the intrinsic adjacent null matchings determines the other two maps. Test their linearity and the 27 tensor coordinates. Unlike a relative null composition, this uses the actual third contraction matching. The full small replay is below, followed by the rank-six sparse replay.

```js

const N=8,perms=[[0,1,2],[1,2,0],[2,0,1],[1,0,2],[0,2,1],[2,1,0]];
const linmap=(a,b,c)=>Array.from({length:8},(_,x)=>(x&1?a:0)^(x&2?b:0)^(x&4?c:0));
const gl=[];for(let a=1;a<8;a++)for(let b=1;b<8;b++)if(a!==b)for(let c=1;c<8;c++)if(c!==a&&c!==b&&c!==(a^b))gl.push(linmap(a,b,c));
const inv=f=>{let g=[];f.forEach((y,x)=>g[y]=x);return g;};
const lin=f=>linmap(f[1],f[2],f[4]).every((x,i)=>x===f[i]);
const bitpar=x=>{let y=0;while(x){x&=x-1;y^=1;}return y;};
const F=Array.from({length:512},(_,M)=>linmap(M&7,M>>3&7,M>>6&7));
const nr=F.map(f=>[...f].filter(x=>!x).length);
function border(f){let B=[];for(let x=1;x<8;x++){let a=0,r=1;for(let j=0;j<3;j++)if(x>>j&1)a^=f[x]<<(3*j);
 while(a){let j=31-Math.clz32(a);if(!B[j]){B[j]=[a,r];break;}a^=B[j][0];r^=B[j][1];}
 if(a===0&&r)return false;}return true;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function examine(u,v,w){
 const M=linmap(u,v,w),E=[Array(8).fill(0),Array(8).fill(0),Array(8).fill(0)];
 for(let x=1;x<8;x++){
  let k,l;for(let y=1;y<8;y++){if(!F[M[x]][y])k=y;if(F[M[x]].every(z=>!bitpar(y&z)))l=y;}
  if(!k||!l)return;E[0][x]=k;E[2][l]=x;
 }
 if(new Set(E[0]).size!==8||new Set(E[2]).size!==8||!border(E[0])||!border(inv(E[2])))return;
 for(let y=1;y<8;y++)for(let z=1;z<8;z++)if(M.every(m=>!bitpar(F[m][y]&z)))E[1][y]=z;
 if(new Set(E[1]).size!==8)throw Error("orthogonal leg");
 const sym=[0,0,0,0,0,0], order={};function lookup(i,j){return j===(i+1)%3?E[i]:inv(E[j]);}
 const K=inv(E[0]),L=inv(E[1]);for(let [pi,p] of perms.entries()){
 const B=lookup(p[0],p[1]),C=lookup(p[1],p[2]);for(let A of gl){let X=K.map(y=>B[A[y]]),Y=L.map(y=>C[X[y]]);if(!lin(X)||!lin(Y))continue;
 let ok=true;for(let x of [1,2,4])for(let y of [1,2,4])for(let z of [1,2,4]){let t=[];t[p[0]]=A[x];t[p[1]]=X[y];t[p[2]]=Y[z];if(bitpar(F[M[t[0]]][t[1]]&t[2])!==bitpar(F[M[x]][y]&z))ok=false;}
 if(!ok)continue;sym[pi]++;let map=Array.from({length:24},(_,q)=>8*p[q>>3]+[A,X,Y][q>>3][q&7]),seen=new Set(),m=1;
 for(let q=0;q<24;q++)if(!seen.has(q)){let t=q,l=0;do{seen.add(t);l++;t=map[t];}while(t!==q);m=m*l/gcd(m,l);}
 const ty=pi===0?"id":pi<=2?"cycle":"swap";order[ty+":"+m]=(order[ty+":"+m]??0)+1;
 }}
 return {M:[u,v,w],E,sym,order};
}
const z=17,A=Array.from({length:512},(_,i)=>i).filter(i=>nr[i]===2&&nr[i^z]===2);
const bins={};let done=0,count=0;
for(let a of A)for(let b of A){if(nr[a^b]!==2||nr[z^a^b]!==2)continue;done++;let s=examine(z,a,b);if(!s)continue;count++;const key=s.sym.join()+":"+JSON.stringify(Object.entries(s.order).sort());if(!bins[key])bins[key]=[0,s];bins[key][0]++;}
const res={A:A.length,done,count,bins};
if(count!==672||done!==9216||Object.keys(bins).length!==1||Object.values(bins)[0][1].order["cycle:12"]!==12)throw Error("control");

```

```js

const mul=(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&64)a^=67;}return z;};
const pw=(a,k)=>{for(let i=0;i<((k%6)+6)%6;i++)a=mul(a,a);return a;};
const tr=a=>{let t=0;for(let i=0;i<6;i++)t^=pw(a,i);return t;};
const orb=[];let seen=new Set();for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 let key=i*6+j;if(seen.has(key))continue;let a=i,b=j,O=[];
 do{O.push([a,b]);seen.add(6*a+b);[a,b]=[(6-b)%6,(a-b+6)%6];}while(a!==i||b!==j);
 orb.push(O);
}
const opts=orb.map(O=>{let [i,j]=O[0],C=[];for(let c=1;c<64;c++){
 if(O.length===1&&pw(c,-j)!==c)continue;
 const ts=[{i,j,c}];
 if(O.length===3)for(let q=1;q<3;q++){let p=ts[q-1];ts.push({i:(6-p.j)%6,j:(p.i-p.j+6)%6,c:pw(p.c,-p.j)});}
 const rows=Array.from({length:64},()=>new Uint8Array(6));
 for(let x=1;x<64;x++)for(let y=0;y<6;y++){
  let r=0;
  for(let z=0;z<6;z++){let s=0;for(let t of ts)s^=mul(t.c,mul(x,mul(pw(1<<y,t.i),pw(1<<z,t.j))));r|=tr(s)<<z;}
  rows[x][y]=r;
 }
 C.push({c,rows,ts});
 }return C;});
function rank(rows){let a=[...rows],r=0;for(let j=0;j<6;j++){let k=r;while(k<6&&!(a[k]>>j&1))k++;if(k===6)continue;[a[r],a[k]]=[a[k],a[r]];for(let i=r+1;i<6;i++)if(a[i]>>j&1)a[i]^=a[r];r++;}return r;}
const order=[1,2,4,8,16,32,...Array.from({length:63},(_,i)=>i+1).filter(x=>(x&(x-1))!==0)];
const parity=x=>{x^=x>>3;x^=x>>2;x^=x>>1;return (0x6996>>(x&15))&1;}; // border uses exact alternate below
const bitpar=x=>{let p=0;while(x){x&=x-1;p^=1;}return p;};
function linOK(partner){let B=[];for(let x=1;x<64;x++){let row=1n<<36n;for(let i=0;i<6;i++)if(x>>i&1)row^=BigInt(partner[x])<<BigInt(6*i);while(row){let j=row.toString(2).length-1;if(j===36&&row===1n<<36n)return false;if(j===36){ // pivot in coefficient, not rhs
  const z=row^(1n<<36n);j=z.toString(2).length-1;
 }if(B[j]===undefined){B[j]=row;break;}row^=B[j];}}return true;}
let count=[0,0],passed=[0,0],bd=[0,0],samples=[];
function test(A,B,arity){count[arity]++;const rr=x=>A.rows[x].map((r,j)=>r^(B?B.rows[x][j]:0));
 for(let x of order)if(rank(rr(x))!==5)return;
 passed[arity]++;let f=new Uint8Array(64);for(let x=1;x<64;x++)for(let y=1;y<64;y++){const R=rr(x);let t=0;for(let i=0;i<6;i++)if(y>>i&1)t^=R[i];if(!t){f[x]=y;break;}}
 if(new Set(f).size!==64)return;
 let ok=linOK(f);if(ok)bd[arity]++;
 if(samples.length<24)samples.push([A.ts,B?.ts??[],ok]);
}
for(let i=0;i<opts.length;i++){for(let a of opts[i])test(a,null,0);
 for(let j=i+1;j<opts.length;j++)for(let a of opts[i])for(let b of opts[j])test(a,b,1);}
if(count[0]!==762||count[1]!==266499||passed[0]||passed[1])throw Error("sparse census");
```
