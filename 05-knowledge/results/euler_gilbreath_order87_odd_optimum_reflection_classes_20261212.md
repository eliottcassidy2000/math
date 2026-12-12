# Full dihedral count of odd order-87 optimum banks

Let m=2h+1 be odd and R(m) the [rotation class count](euler_gilbreath_order87_odd_optimum_rotation_classes_20261212.md). Up to physical rotations *and* reflections the number of optimum banks is exactly

    ( R(m) + 1 + 2*2^h + 4*4^h + 8*8^h )/2.

It is 799 at m=3 and 26957 at m=5. Unlike the even case, it is important to count reflection contributions at labelled level: a bank of smaller period may have several axes.

## Axis and two boundary rules

Work on the effective 32m-circle, with L=16m. A bank has an odd number 9m of marks, so any fixing reflection has a fixed site and its parameter is even. All such reflections are rotation-conjugate to x->-x. Its two fixed sites 0 and L are antipodes and therefore exactly one must be marked. The half-turn exchanges the choices. Count only configurations with a mark at 0; call this F(h).

The half-interval ends at H=L/2=16h+8. Here the same reflection exchanges phases, so the endpoint H is unmarked and its residue 8 must be full. The residue 0 is partial. The partial residue mask is negation-invariant and has size nine. The half-word has h full 16-site mark blocks followed by an eight-site tail. The continuation is v[-i]=v[i] at the left and v[H+i]=Jv[H-i] at the right. As in the even proof, test at both centers for any forbidden pair of distance at most eight; the reflected or phase-swapped remainder introduces nothing else. This includes h=0, which is only a half-word of eight sites.

## Exact finite computation and Burnside

The replay counts the weighted final eight-site tails. For each mask with ordinary-block transfer T, initial column x and final row y, it checks the claimed ratio r by checking that y T^j (T-rI)x=0 for j=0 through one less than the number of coaccessible ordinary states. Cayley-Hamilton proves the identity for all later j. It also connects the h=0 count to h=1. There are six contributing masks (base, ratio): (2,4), (1,1), (4,8), (2,2), (2,4), (4,8). Thus F(h)=1+2*2^h+4*4^h+8*8^h.

In Burnside over the dihedral group of order 64m, the rotation contribution to the numerator is 32m R(m). There are 16m even-axis reflections each with 2F(h) fixed labelled banks, and no odd-axis contributions. This yields the formula.

```js
const S=6561, shift=Array(S), A=Array(S), B=Array(S);
for(let h=0;h<S;h++){shift[h]=(h%2187)*3;let x=h,a=0,b=0;for(let t=0;t<8;t++){if(x%3===1)a|=1<<t;if(x%3===2)b|=1<<t;x=x/3|0;}A[h]=a;B[h]=b;}
const P=(c,i)=>(c>>((i+16)%16))&1, pc=c=>c?1+pc(c&(c-1)):0;
function spec(c){
 const f=Array.from({length:8},(_,r)=>2-P(c,r)-P(c,r+8));
 return Array.from({length:16},(_,b)=>{
  let mask=0;if(!P(c,b))return -1;
  for(let d=1;d<=8;d++){
   const a=(b+16-d)%16,r=a%8,s=b%8;if(!P(c,a))continue;
   if((r-s)%2){if(!f[r]||!f[s])mask|=1<<(d-1);}
   else if(d===8 && !f[r])
    for(let j=1-r%2;j<8;j+=2)if(f[j]===0||(f[j]===1&&[j,j+8].some(t=>!P(c,t)&&(t-a+16)%16<=8))){mask|=1<<(d-1);break;}
  }
  return mask;
 });
}
function top(c,target=9){
 const F=spec(c), avail=Array(17).fill(0);let W=[];
 for(let i=15;i>=0;i--)avail[i]=avail[i+1]+(F[i]>=0);
 function visit(t,h,k,state,prefix){
  if(k+avail[t]<target)return;
  if(t===16){if(k===target)W.push([state,prefix,h]);return;}
  visit(t+1,shift[h],k,state*3,t<8?prefix*3:prefix);
  if(F[t]>=0){if(!(A[h]&F[t]))visit(t+1,shift[h]+1,k+1,state*3+1,t<8?prefix*3+1:prefix);
              if(!(B[h]&F[t]))visit(t+1,shift[h]+2,k+1,state*3+2,t<8?prefix*3+2:prefix);}
 }
 visit(0,0,0,0,0);return W;
}

function swap(h,L){let y=0, k=1;for(let i=0;i<L;i++){const a=h%3;h=h/3|0;y+=(a===0?0:3-a)*k;k*=3;}return y;}
function digits(h,L){const a=Array(L);for(let i=L-1;i>=0;i--){a[i]=h%3;h=h/3|0;}return a;}
function adj(c,W,Z=W){
 const F=spec(c);
 return W.map(([,p,h])=>Z.reduce((U,[,p2],j)=>{
   let x=h, t=0;for(const d of digits(p2,8)){
     if(d && (F[t]<0|| ((d===1?A[x]:B[x])&F[t])))return U;
     x=shift[x]+d;t++;
   }
   return U|1n<<BigInt(j);
 },0n));
}



function bcheck(F,at,val){
 for(let j=-7;j<=8;j++)for(let i=-8;i<j;i++){
  if(i>0||j<0||j-i>8)continue;
  if(val(i)!==0&&val(i)===val(j)&&((F[(at+j+16)%16]>>(j-i-1))&1))return false;
 }
 return true;
}
const out=[];
for(let c=1;c<65536;c+=2)if(!(c&256)&&pc(c)===9&&Array.from({length:16},(_,j)=>j).every(j=>P(c,j)===P(c,-j))){
 const F=spec(c), W=top(c);
 const left=d=>d[0]===1&&bcheck(F,0,i=>d[Math.abs(i)]||0);
 const right=d=>bcheck(F,8,i=>i<=0?(d[8+i]||0):(d[8-i]?3-d[8-i]:0));
 const Q=Array.from({length:6561},(_,j)=>j).filter(j=>{
  const d=digits(j,8); return d.every((x,k)=>!!x===!!P(c,k))&&right(d)
    &&d.every((x,b)=>!x||d.slice(0,b).every((z,a)=>z!==x||!(F[b]>>>(b-a-1)&1)));
 });
 const Y=adj(c,W), D=adj(c,W,Q.map(j=>[0,j]));
 let x=W.map(([j])=>BigInt(+left(digits(j,16))));
 const step=x=>W.map((_,j)=>x.reduce((s,a,i)=>s+(((Y[i]>>BigInt(j))&1n)?a:0n),0n));
 const yes=D.map(y=>Q.reduce((z,_,i)=>z+((y>>BigInt(i))&1n),0n));
 const live=new Set(W.flatMap((_,i)=>yes[i]?[i]:[]));
 for(const j of live)for(let i=0;i<W.length;i++)if((Y[i]>>BigInt(j))&1n)live.add(i);
 x=x.map((a,i)=>live.has(i)?a:0n);
 const z=step(x).map((a,i)=>live.has(i)?a:0n);

 const rate=({27309:4,43691:1,46171:8,54359:2,59439:4,61471:8})[c]??0;
 const count=x.reduce((s,a,i)=>s+yes[i]*a,0n);
 const base=Q.filter(j=>left(digits(j,8))).length;
 if(count!==BigInt(base*rate))throw Error("bad initial "+c);
 let v=z.map((b,i)=>b-BigInt(rate)*x[i]);
 for(let k=0;k<live.size;k++){
  if(v.reduce((s,a,i)=>s+yes[i]*a,0n)!==0n)throw Error("not annihilated "+c);
  v=step(v).map((a,i)=>live.has(i)?a:0n);
 }
 if(base)out.push([c,base,rate]);
}
if(JSON.stringify(out)!=='[[27309,2,4],[43691,1,1],[46171,4,8],[54359,2,2],[59439,2,4],[61471,4,8]]')throw Error("census");
console.log(out);
```
