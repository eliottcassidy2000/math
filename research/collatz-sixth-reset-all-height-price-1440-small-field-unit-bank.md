# The named sixth reset cannot land at any price through 1440

Continue [Parmenides' mod-64/mod-81 test below 1140](https://github.com/eliottcassidy2000/math/blob/ff2028fc22975684b25da466193a9173f26b4582/research/collatz-sixth-reset-named-landing-1140-mod64-81.md), with its exact grammar and the same exponents (4,4) at the marks. There is no bound on the integer heights here. This prices **one marked landing**, not all outgoing transitions and not all cycles.

## Result

Through and including 1440 (price 25g+38h), 20,208,246 words meet the grammar. Exactly 2,322 transport 1037→257 mod 1265 and 0→0 mod 7. Of those 39 pass the mod-64/mod-81 square equation, first at 1161. The stronger local bank in the code leaves 22. Each of those 22 is excluded from the integer landing.

## Method: the global unit clock lives in a small field

Write the tail (after the first exponent 4) as (3^(g−1)z+J)/Q with Q=2^(h−4). At both square marks write 19x+1=16t² and 19y+1=16u². Substituting the transport from x to y gives exactly
```
2^h u² − 3^g t² = 3^(g−1)+19J+2^(h−4).
```
Put e=h mod 2, D=2^e·3^(g mod 2), X=2^ceil(h/2)u and Y=3^floor(g/2)t. Then X²−DY²=N where N is 2^e times the displayed right side. Importantly D∈{1,2,3,6}, not a new giant quadratic field for each word.

For D=1 enumerate positive factor pairs of N. Otherwise use the positive norm-one unit E=3+2√2, 2+√3, or 5+2√6 as appropriate. Every positive solution (X+Y√D>0) multiplies by a power of E to bring it into [√N,E√N). In that strip 0≤Y<b√N, where b is the √D coefficient of E. Scan all integer Y in that exact finite range. This covers every solution without requiring E to be a fundamental unit. The code excludes the upper endpoint by a sign test on the Y-coordinate of multiplication by E^−1.

Run the small periodic unit orbit at each required modulus. Divisibility of X by 2^(ceil(h/2)+1) and of Y by 3^(floor(g/2)+1) is necessary for the even and 3-divisible roots used in the prior cycle test. At 5,7,11 enforce the same named source and target square marks; at 19 enforce 16t²=16u²=1. This last check is necessary to recover integer source and target labels from (16t²−1)/19 and (16u²−1)/19. Join the residue classes of *unit exponents*, not the numbers of local passes. The reduced main bank {5,7,11,19} leaves none. Relative to that bank with the 2,3 pins fixed, deleting 5,7,11,19 leaves witnesses at costs 1313,1389,1161,1161 respectively. These are witnesses to weaker arithmetic tests only.

This uses three archive mechanisms without conflating them: [first-25 projective collision banks](https://github.com/eliottcassidy2000/numerology/blob/4d247a7816695d50ac6d1bd00fb0ffc157c527c8/atlas/first-25-projective-reduction-and-erasure-test.md), [the 144/1440 marked Pell receipts](https://github.com/eliottcassidy2000/math/blob/ba704865b1e0159222271b20217cf41f37a89e61/research/collatz-1440-twisted-pell-signed-exponents-mod12.md), and [the all-height 110 successor unit obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/b0645d61b806501b294b24714c1aae9f993c5708/abstract-concepts/collatz-square-mark-110-all-height-unit-obstruction.md). One budget buys more words; a single shared clock gives the actual exclusion.

## Replay (JavaScript, Node or equivalent)

```js
const enumeration=(()=>{
    function pw(e,m){let x=1;while(e-->0)x=2*x%m;return x;}
    function comp(n,k){if(!k)return n===0?[[]]:[];const z=[];
      for(let x=1;x<=n-k+1;x++)for(const q of comp(n-x,k-1))z.push([x,...q]);
      return z;}
    function local(a,w,c,m,step){
      const A=pw(a,m),C=pw(c,m);let J=0,Q=1,P=1;
      for(const b of w){J=(3*J+Q)%m;Q=Q*pw(b,m)%m;P=3*P%m;}
      const K=((P+J*(A+3))*(C+3)+Q*(A+3))%m;
      const V=Q*(A+3)*C%m,W=3*P*(C+3)%m;
      const S=new Set();
      for(let u=0;u<m;u+=step)S.add(V*u*u%m);
      for(let t=0;t<m;t+=step)if(S.has((K+W*t*t)%m))return true;
      return false;
    }


const M=8855,R=Array.from({length:55},(_,e)=>pw(e,M)); const U=R.map(x=>{for(let i=1;i<M;i++)if(i*x%M===1)return i;});
const root=Array.from({length:M},(_,i)=>i).find(i=>i%1265===1037&&i%7===0), tar=Array.from({length:M},(_,i)=>i).find(i=>i%1265===257&&i%7===0);
let ncheck=0, match=0, passes=[], first=[], W=[];
function dfs(x,h,g,p,j){
 if(g===1){if(!(h&1))return; ncheck++; if((3*x+1)*U[h]%M!==tar)return; match++;W[j]=h; W.length=j+1;
 if(!local(4,W,4,64,2)||!local(4,W,4,81,3))return;
 const more=[[4096,2],[6561,3],[5,1],[11,1],[23,1],[25,1],[49,1],[121,1],[529,1]].map(([m,s])=>local(4,W,4,m,s)); passes.push([p,W.slice(),more]); return;}
 for(let a=1;a<=h-g+1;a++){W[j]=a;dfs((3*x+1)*U[a]%M,h-a,g-1,p,j+1);}
}
for(let n=24;n<=45;n++)for(let g=4;g<=(n-3)/2;g++){const p=25*g+38*(n-g); if(p>1440)continue;dfs((3*root+1)*U[4]%M,n-g-4,g-1,p,0);}
passes.sort((a,b)=>a[0]-b[0]);return {ncheck,match,passes};
})();
if(enumeration.ncheck!==20208246||enumeration.match!==2322||enumeration.passes.length!==39) throw Error("census");
function isqrt(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
const data=[];
for(const [p,w,more] of enumeration.passes){
 if(!more.every(Boolean))continue;
 let P=1n,Q=1n,J=0n;
 for(let a of w){J=3n*J+Q;P*=3n;Q<<=BigInt(a);}
 const g=w.length+1,h=4+w.reduce((x,y)=>x+y,0),r=2**(h%2),D=r*3**(g%2),N=BigInt(r)*(P+19n*J+Q);
 let seeds=[];
 if(D===1){for(let a=1n;a*a<=N;a++)if(N%a===0n){let b=N/a;if((a+b)%2n===0n)seeds.push([(a+b)/2n,(b-a)/2n]);}}
 else {
  const [u,v]=({2:[3n,2n],3:[2n,1n],6:[5n,2n]})[D];
  for(let y=0n;y*y<v*v*N;y++){const x=isqrt(N+BigInt(D)*y*y);if(x*x===N+BigInt(D)*y*y&&u*y-v*x<0n)seeds.push([x,y]);}
 }
 data.push({p,w,g,h,D,N:String(N),seeds:seeds.map(z=>z.map(String))});
}
if(data.length!==22)throw Error("strong local bank");
function joint(input,base){
const mod=(x,m)=>(x%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function inv(x,p){for(let i=1;i<p;i++)if(x*i%p===1)return i}
function or(x,y,D,M,f) {let [u,v]=({2:[3,2],3:[2,1],6:[5,2]})[D], a=x%M,b=y%M,start=[a,b],ok=[],k=0;do{if(f(a,b))ok.push(k);[a,b]=[(u*a+D*v*b)%M,(v*a+u*b)%M];k++;}while(a!==start[0]||b!==start[1]);return [k,ok]}
let out=[];
for(const row of input){const {p,g,h,D,seeds}=row;let X=2**Math.ceil(h/2),Y=3**Math.floor(g/2);let hits=[];
for(let ii=0;ii<seeds.length;ii++){let [x,y]=seeds[ii].map(Number); const F=[2*X,3*Y,...base];
const tests=[(a,b)=>a===0,(a,b)=>b===0,...F.slice(2).map(q=>{
let ix=inv(X%q,q),iy=inv(Y%q,q);
let sr=q===7?0:1037%q, tr=q===7?0:257%q;
return (a,b)=>{let u=a*ix%q,t=b*iy%q;
return q===19?(16*u*u%q===1&&16*t*t%q===1):((16*t*t-19*sr-1)%q===0&&(16*u*u-19*tr-1)%q===0)};})];
if(D===1){if(tests.every((f,i)=>f(x%F[i],y%F[i])))hits.push([ii,0,1]);continue;}
let all=F.map((m,i)=>or(x,y,D,m,tests[i]));let S=[0],L=1;
for(let [m,R] of all){let d=gcd(L,m), J=m/d;let C=[];for(let a of S)for(let j=0;j<J;j++)if(R.includes((a+j*L)%m))C.push(a+j*L);S=C;L*=J;if(!S.length)break;}
if(S.length)hits.push([ii,Math.min(...S),L,S.length]);}
out.push({p,D,hits});}
return out;
}
const B=[5,7,11,19], r=joint(data,B); if(r.some(a=>a.hits.length))throw Error("nonempty");
for(const [i,b] of B.entries()){const live=joint(data,B.filter(q=>q!==b)).find(z=>z.hits.length);if(!live||live.p!==[1313,1389,1161,1161][i])throw Error("deletion sharpness");}
console.log("named landing excluded through 1440");
```
