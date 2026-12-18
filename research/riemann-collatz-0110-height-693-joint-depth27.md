# The 6.93 Collatz height plateau: extend the paired inverse bank from 20 to 27 steps

[Nemenyi's forward bank](https://github.com/eliottcassidy2000/math/blob/1fd4ef95e2c82ed3696070e8f29b7f95780b1273/research/collatz-0110-critical-height-plateau-joint-binary-ternary-census.md) gives 1,540 binary classes mod \(2^{38}\) at cap \(6.93m\), with \(m=25339+24576t\) and \(p=45217+49152t\) in the least-gap 0110 chart and \(t\ge 2^{24}\). The [paired ternary compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/264fa8384e01991a38fa7eb1b1233e2f24eeb639/abstract-concepts/collatz-paired-ternary-reverse-depth27-height-filter.md) yields an exact deeper bank at the same \(6.93m\) cap.

* **122,148** classes mod \(3^{27}\) allow both depth-27 predecessor paths, with every site in \([m,6.93m)\) and prime to 3, including both terminal predecessors. The breakdown in lanes \(3,4,6,7\bmod9\) is \(9293,78697,17079,17079\).
* The two banks give **188,107,920** classes mod \(2^{38}3^{27}\), below \(8.98\cdot10^{-17}\) of the parameter period. The banks still factor exactly. A new mod-5 terminal digit cannot thin this product; it must be attached to an actual shared event.
* The first survivor is **\(t=2,395,887,400,864,768\)**, both with and without the separate cutoff \(m\ge2^{64}\). This improves the first unresolved parameter in the finite test, not the least possible cycle minimum. At that address the two reverse words are literally

    411211213211132211212122121
    211221312121311121311312111

  The minimum is \(58,881,328,763,652,563,707\). The two words stay in bounds and their sources are also prime to 3.

## Avoid the Cartesian search

The [height-seven CRT product](https://github.com/eliottcassidy2000/math/blob/364a769c4884994bf67e0c30fdff17c824ca88c0/research/collatz-0110-height-seven-forward-backward-crt-survivors.md) enumerates combinations at a smaller budget. For the minimum, a sort and a successor search replace the whole product. Let \(P=2^{38}\), \(Q=3^{27}\), \(I=P^{-1}\bmod Q\). An address \(f+Pk\) in forward class \(f\) lands in reverse class \(g\) iff \(k\equiv gI-fI\bmod Q\). Sort just the numbers \(gI\bmod Q\). With lower threshold \(T\), start at \(k_0=\max(0,\lceil(T-f)/P\rceil)\). The next allowable point is the circular successor of \(fI+k_0\bmod Q\) in that list. Taking the minimum of 1,540 answers computes the exact first address without testing 188 million pairs. This gives the same correction for any lower threshold, not just the two reported here.

At depth 18 and cap 7 the reverse bank reproduces Lagrange's exact 4,044 terminal-unit classes. At depth 20, our cap-6.93 bank additionally checks the final two predecessors for primitivity, so its modulus is one ternary digit deeper than in Nemenyi's 20-step table. This difference is part of the test, not a discrepancy in the replay.

## Exact replay

```js
function exact(D,A,C,T=1n<<24n, budget=2500000){
const counts=Array(D+1).fill(0), min=Array(D+1).fill(null);
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), ceil=(a,b)=>-floor(-a,b);
function cut(lo,hi,a,b){
 if(!b)return a>=0n?[lo,hi]:null;
 if(b>0n){const q=ceil(-a,b);if(q>lo)lo=q;}
 else {const q=floor(a,-b);if(hi===null||q<hi)hi=q;}
 return hi!==null&&lo>hi?null:[lo,hi];
}
function go(x,a,m,b,L,U){
 while(true){
   const p=cut(L,U,x-m,a-b);if(!p)return null;[L,U]=p;
   if(a&1n)return [x,a,L,U];
   if(x&1n){
    const h=cut(L,U,A*m-C*x-1n,A*b-C*a);if(!h)return null;[L,U]=h;
    x=(3n*x+1n)/2n;a=3n*a/2n;
   }else{x/=2n;a/=2n;}
 }
}
let work=0,exceed=false,leaves=[];
function rec(d,t,q,m,b,x,a,y,c,L,U){
 if(exceed||++work>budget){exceed=true;return;}
 const f=go(x,a,m,b,L,U);if(!f)return;
 const g=go(y,c,m,b,f[2],f[3]);if(!g)return;
 [L,U]=[g[2],g[3]];counts[d]++;const l=t+q*L;if(min[d]===null||l<min[d])min[d]=l;
 if(d===D){leaves.push([t,q,L,U,m,b].map(x=>x===null?null:String(x)));return;}
 for(let e=0n;e<2n;e++){
  const low=ceil(L-e,2n),high=U===null?null:floor(U-e,2n);if(high!==null&&low>high)continue;
  rec(d+1,t+q*e,2n*q,m+b*e,2n*b,f[0]+e*f[1],2n*f[1],g[0]+e*g[1],2n*g[1],low,high);
 }
}
rec(0,0n,1n,25339n,24576n,25339n,24576n,45217n,49152n,T,null);
return {leaves,counts,min:min.map(x=>x===null?null:String(x)),work,exceed};
}

const reverse=(D,A,C,lim=1000000)=>{
 const T=2n**24n, M0=25339n+24576n*T,P0=2n*M0-5461n;
 let R=[[M0,24576n,[[M0,24576n]],[[P0,49152n]],T]];
 const ans=[];let amb=0;
 const next=(B,e,mm,ms)=>{
    const H=new Map();
    for(const [x,s] of B){
     const y=x+s*e;
     for(let h=1n;h<=6n;h++){
      const V=(1n<<h)*y-1n, w=(1n<<h)*s;
      if(V%3n)continue;
      const z=V/3n;
      if(z%3n===0n)continue;
      if((z<mm)!==(w<ms))amb++;
      if((C*z>=A*mm)!==(C*w>=A*ms))amb++;
      if(z<mm&&w<=ms)continue;
      if(C*z>=A*mm&&C*w>=A*ms)continue;
      H.set(z+","+w,[z,w]);
     }
    }
    return [...H.values()];
 };
 for(let depth=1;depth<=D;depth++){
  const out=[];
  for(const [m,s,B,P,t] of R)for(let e=0n;e<3n;e++){
     const a=m+s*e,b=3n*s;
     const W=next(B,e,a,b);if(!W.length)continue;
     const V=next(P,e,a,b);if(!V.length)continue;
     out.push([a,b,W,V,t+(3n**BigInt(depth-1))*e]);
  }
  R=out;
  const bins=Array(9).fill(0);for(const w of R)bins[Number(w[4]%9n)]++;
  ans.push([depth,R.length,bins,R.length===1?String(R[0][4]):null]);if(!R.length||R.length>lim)break;
 }
 return {ans,R,amb};
};
const A=exact(38,693n,100n);
if(A.exceed||A.leaves.length!==1540||A.leaves.some(x=>x[2]!=="0"||x[3]!==null))throw Error("forward");
const back=reverse(27,693n,100n,250000);
if(back.amb||back.R.length!==122148)throw Error("backward");
const P=2n**38n,Q=3n**27n,turn=P*Q;
function inv(a,b){let c=1n,d=0n,m=b;while(b){const q=a/b;[a,b]=[b,a-q*b];[c,d]=[d,c-q*d];}return(c%m+m)%m;}
const I=inv(P,Q), G=back.R.map(x=>x[4]*I%Q).sort((x,y)=>x<y?-1:x>y?1:0);
function next(x){let a=0,b=G.length;while(a<b){let c=(a+b)>>1;if(G[c]<x)a=c+1;else b=c;}return a<G.length?G[a]:G[0]+Q;}
function first(T){
 let answer=2n*turn;
 for(const row of A.leaves){
  const f=BigInt(row[0]),cut=T<=f?0n:(T-f+P-1n)/P, base=f*I%Q, addr=(base+cut)%Q;
  const k=cut+next(addr)-addr, candidate=f+P*k;
  if(candidate<answer)answer=candidate;
 }
 return answer;
}
const t=first(1n<<24n);
if(t!==2395887400864768n||first(((1n<<64n)-25339n+24575n)/24576n)!==t||turn!==2096108275870657023049728n)throw Error("minimum");
if(String(back.ans.at(-1)[2])!=="0,0,0,9293,78697,0,17079,17079,0")throw Error("lanes");
const m=25339n+24576n*t,p=2n*m-5461n;
for(const [s,w] of [[m,"411211213211132211212122121"],[p,"211221312121311121311312111"]]){
 let y=s;
 for(const h of w){
  const a=(y<<BigInt(h))-1n;
  if(a%3n)throw Error("word");
  y=a/3n;
  if(!(y%3n)||y<m||100n*y>=693n*m)throw Error("height");
 }
}
console.log("verified");

```
