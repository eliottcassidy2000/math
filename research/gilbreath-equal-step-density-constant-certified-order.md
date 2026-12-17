# The three equal-step train density constants have a strict certified order

The [second-order density law](https://github.com/eliottcassidy2000/math/blob/f22211801b5ea9c4d1723b84fc0406c933840525/research/ramanujan-gilbreath-equal-step-train-density-second-term.md) gives a constant C_H for a word's equal-step modular density, and numerical illustrations for A, B and C. Keeping the marked collision intervals gives the following **rational enclosures**, in A,B,C order:

    26.310 ≤ C_A ≤ 26.334
    26.513 ≤ C_B ≤ 26.537
    26.350 ≤ C_C ≤ 26.374.

In particular A has the largest modular step density eventually, then C, then B. For example log(Δ_A(k)/Δ_C(k)) is (C_C−C_A) k/log k + o(k/log k), and the constant difference is at least 0.016. This orders density, not least admissible period, and predicts no actual prime occurrences.

## Exact circle distribution and certified integral

Use cumulative half-gap labels H of maximum W=94. Dilation by two is immaterial to the circle distribution. The breakpoints for the order of all residues ht mod 1 are collision fractions j/d with d a nonzero difference of labels. On a cell, sort the residues at its mediant and keep all consecutive circular gaps as integer lines, including the wrap gap. Their upper envelope is found by ordering slopes and keeping successive line-intersection points. Every resulting affine piece sends a uniform t-coordinate to a uniform gap height, with density 1/|slope| on its image. Thus the entire largest-gap distribution is a sum of rational interval densities, not a sampling approximation. The event denominators divide lcm(1,…,2W), since two integer slopes differ by at most 2W.

Let F(u) be the mass of gaps above 1/u. Integrate the decreasing nonnegative function −log F(u) from 1 to 41 by left and right rectangle sums at step h=1/1024. The first cell is bounded separately: F(u)≥(1−1/u)/W by the wrap gap for t near zero, so its integral is at most h[1+log(W(1+h)/h)]. At all other grid points the code uses rational arithmetic and encloses the logarithm via the first 16 terms of the positive series log x=2 atanh((x−1)/(x+1)), after reduction to 1≤x≤2. The use of decimal fixed point is exact integer truncation, not floating-point evaluation of log. On this reduced range the series ratio is at most 1/9. With scale 10^18, the omitted tail is under 13 units, each iterative power truncation costs fewer than four units, and each division costs under one unit. A log evaluation before range reduction costs fewer than 100 units in total; at most 17 powers of two are needed because F(u)≥1/[94·1025] on the grid. Thus adding 10,000 units safely encloses each complete logarithm. All angle-order and line-intersection products in the replay are exact integers within the JavaScript safe range. The integration and log arithmetic use BigInt.

## Replay
```js
function spectrum(word){
 const H=[0];for(const x of word)H.push(H.at(-1)+Number(x));
 const W=H.at(-1); const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 const rat=(p,q)=>{if(q<0){p=-p;q=-q}let d=gcd(p,q);return [p/d,q/d]};
 const cmp=([a,b],[c,d])=>a*d-b*c, key=x=>x.join("/");
 let L=1n;function gg(a,b){return b?gg(b,a%b):a}
 for(let j=1n;j<=2n*BigInt(W);j++)L=L/gg(L,j)*j;
 let cuts=new Map();for(const d of new Set(H.flatMap(x=>H.map(y=>Math.abs(x-y))))){if(!d)continue;for(let j=0;j<=d;j++){let z=rat(j,d);cuts.set(key(z),z)}}
 const xs=[...cuts.values()].sort(cmp), e=new Map();let pieces=0;
 function add(z,sign,den){const k=key(z);if(!e.has(k))e.set(k,[z,0n]);e.get(k)[1]+=BigInt(sign)*(L/BigInt(den));}
 function val([a,b],[p,q]){return rat(a*p+b*q,q)}
 for(let i=0;i+1<xs.length;i++){
  const lo=xs[i],hi=xs[i+1],p=lo[0]+hi[0],q=lo[1]+hi[1];
  const A=H.map(h=>[h,Math.floor(h*p/q),(h*p)%q]).sort((a,b)=>a[2]-b[2]);
  const by=new Map();
  for(let j=0;j<A.length;j++){let a=A[j],b=A[(j+1)%A.length],m=b[0]-a[0],c=a[1]-b[1]+(j===A.length-1?1:0);by.set(m,Math.max(c,by.get(m)??-Infinity));}
  let hull=[];
  for(const line of [...by].sort((a,b)=>a[0]-b[0])){
   let at=null;
   while(hull.length){const [old,pos]=hull.at(-1);at=rat(old[1]-line[1],line[0]-old[0]);if(pos===null||cmp(at,pos)>0)break;hull.pop();}
   hull.push([line,hull.length?at:null]);
  }
  for(let j=0;j<hull.length;j++){
   let [line,v]=hull[j],w=hull[j+1]?.[1]??null;
   if(v===null||cmp(v,lo)<0)v=lo;if(w===null||cmp(w,hi)>0)w=hi;if(cmp(v,w)>=0)continue;
   let a=val(line,v),b=val(line,w);if(cmp(a,b)>0)[a,b]=[b,a];add(a,1,Math.abs(line[0]));add(b,-1,Math.abs(line[0]));pieces++;
  }
 }
 const ev=[...e.values()].sort((a,b)=>cmp(a[0],b[0])).map(([[p,q],d])=>[BigInt(p)*(L/BigInt(q)),d]);
 let data=[],prev=0n,den=0n,acc=0n;
 for(const [x,d] of ev){acc+=(x-prev)*den;den+=d;prev=x;data.push([x,den,acc]);}
 if(acc!==L*L||den!==0n)throw Error("mass");
 return {data,L,W,pieces,cuts:xs.length}
}
function bounds({data,L,W}){
const S=10n**18n,N=1024,END=40*N,E=10000n;const LL=L*L;
function lane(y){let a=y,total=0n,yy=y*y/S;for(let q=1n;q<=31n;q+=2n){total+=a/q;a=a*yy/S}return 2n*total}
const ln2=lane(S/3n);
function loglo(a,b){let k=0n;while(a>=2n*b){b*=2n;k++;}return k*ln2+lane(S*(a-b)/(a+b))}
let p=data.length-1,left=0n,right=0n;
for(let j=1;j<=END;j++){let i=BigInt(N+j);
 while(p>=0 && data[p][0]*i>BigInt(N)*L)p--;if(p<0)continue;
 const [x,den,acc]=data[p];
 const F=(LL-acc+den*x)*i-den*L*BigInt(N);
 const z=loglo(LL*i,F);
 if(j<END)left+=z+E;if(j>1)right+=z;
}
left+=S+loglo(BigInt(W*(N+1)),1n)+E;
const D=1000n,base=BigInt(N)*S;
return [String(right*D/base),String((left*D+base-1n)/base)];
}
const words=["1212313212331333234231243242313321234321","1212313212331333234233432423133212342121","1233132123313332342312432423133212342121"];
for(const w of words) console.log(bounds(spectrum(w)).join(" "));
```
The integers returned are the displayed endpoints in thousandths.
