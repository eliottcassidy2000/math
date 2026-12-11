# Exact ninth-trace phase diagram on the regular septets

Under independent arc reversals, [the directed ninth-trace calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797032138903529) gives the opposite extremum from trace seven. Here the flip count is fixed instead. On the seven-vertex regular tournaments:

* Paley **strictly minimizes** the expected ninth trace at exactly six budgets: \(6,7,8,13,14,15\) reversed arcs out of 21.
* It **strictly maximizes** it at every other fixed budget.
* Yet a mixture of just **two budgets** makes it neither. Choose no flips with probability \(1/64\); otherwise choose exactly six uniformly. Then a triangle-flipped Paley is higher by \(16335/5168\), and the carousel is lower by \(507843/41344\). Thus one fixed budget cannot yield mixed signs at this order, but two suffice.

This is a closed-walk result, not a simple-cycle comparison or a claim about larger orders.

## Direct coefficient certificate

There are precisely three regular labeled orbits at order seven: Paley, its one-cyclic-triangle flip, and the carousel, of sizes 240, 1,680 and 720. The replay labels their full permutation orbits and checks all \(2^{21}\) tournaments for any additional regular one.

For each closed indexed length-nine word, record the distinct unordered edge addresses whose traversals already agree with the orientation (no flip needed), and the addresses whose traversals require a flip. If an address appears in both lists, that word cannot occur in any tournament. Otherwise, if the lists have combined size \(k\) and \(r\) flips required, its independent-flip contribution to the scaled trace \(512\operatorname{tr}(A^9)\) is
\[
 2^{9-k}(1-\rho)^r(1+\rho)^{k-r},
 \qquad \rho=1-2\varepsilon .
\]
This gives exact directed walk coefficients without assuming an invariant-theory reduction. The coefficients for competitor minus Paley are:

| competitor | degree 4 | degree 6 | degree 8 |
|---|---:|---:|---:|
| triangle flip | −494208 | 145152 | 72576 |
| carousel | −1153152 | −217728 | 16128 |

The carousel row agrees with the direct septet calibration in the cited Slack note after reversing its sign convention. It also supplies a check on extending the displayed invariant formula for degree six: on this carousel-minus-Paley comparison the values of \(\Delta R_4,\Delta R_6,\Delta\Theta\), with the conventional signed trace \(R_6=\operatorname{tr}(D^6)\), are \(448,-12096,0\). Under those conventions the displayed general coefficient formula in that note evaluates to \(350784\) rather than \(-217728\). The present result uses only direct word coefficients and does not extrapolate that polynomial identity.

## Exact fixed-count transform

Each monomial in distinct reversal signs of degree \(j\) gets expectation
\[
 K_j/\binom{21}{j},\qquad
 (j+1)K_{j+1}=(21-2f)K_j-(21-j+1)K_{j-1},
\]
where \(f\) is the fixed flip count and \(K_0=1,K_1=21-2f\). This substitutes the same expectation for all terms in the independent-flip coefficient of degree \(j\). The formula is symmetric in \(f\) and \(21-f\) for the even degrees here. At \(f=6\), the triangle and carousel contrasts are \(26640/2261\) and \(19071/646\); at \(f=0\), they are \(-540,-2646\). Their mixtures give the signs and values above.

## Standalone integer replay

~~~js
function mk(n,type){
 const Q=new Set(Array.from({length:n-1},(_,j)=>(j+1)**2%n));
 const d=(i,j)=>i===j?0:2*+(type==="carousel"?(j-i+n)%n<n/2:Q.has((j-i+n)%n))-1;
 const D=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>d(i,j)));
 if(type==="flip"){let b=2;while(d(1,b)!==1||d(b,0)!==1)b++;
 for(const [i,j] of [[0,1],[1,b],[b,0]]){D[i][j]*=-1;D[j][i]*=-1;}
 }
 return D;
}
function hist(D){
 const n=D.length, H=Array.from({length:10},()=>Array(10).fill(0));
 const add=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j){
  let a=Math.min(i,j),b=Math.max(i,j);
  add[i][j]=1<<(b*(b-1)/2+a);
 }
 for(let start=0;start<n;start++){
  function dfs(t,i,U,V,k,r){
   if(t===8){
    if(i===start)return;
    const bit=add[i][start],flip=D[i][start]<0;
    if(bit&(flip?U:V))return;
    if(bit&(U|V)){H[k][r]++;return;}
    H[k+1][r+flip]++; return;
   }
   for(let j=0;j<n;j++)if(i!==j){
    const bit=add[i][j],flip=D[i][j]<0;
    if(bit&(flip?U:V))continue;
    if(bit&(U|V))dfs(t+1,j,U,V,k,r);
    else if(flip)dfs(t+1,j,U,V|bit,k+1,r+1);
    else dfs(t+1,j,U|bit,V,k+1,r);
   }
  }
  dfs(0,start,0,0,0,0);
 }
 return H;
}
function polynomial(H){
 const C=Array(10).fill(0);
 for(let k=0;k<=9;k++)for(let r=0;r<=k;r++)if(H[k][r]){
  let P=[1];for(let i=0;i<k;i++){let Q=Array(P.length+1).fill(0);P.forEach((a,j)=>{Q[j]+=a;Q[j+1]+=a*(i<r?-1:1)});P=Q;}
  for(let j=0;j<=k;j++)C[j]+=H[k][r]*(1<<(9-k))*P[j];
 }
 return C;
}

function classes(){
 const types=['Paley','flip','carousel'],G=new Uint8Array(1<<21);
 function rec(S){return S.length?S.flatMap(x=>rec(S.filter(y=>y!==x)).map(l=>[x,...l])):[[]]}
 const P=rec([0,1,2,3,4,5,6]);let k=0;
 for(const t of types){let n=0,D=mk(7,t);k++;
  for(const a of P){let b=0,j=0;for(let u=0;u<7;u++)for(let v=u+1;v<7;v++)b|=+(D[a[u]][a[v]]>0)<<j++;
    if(G[b]&&G[b]!==k)throw Error("orbits merge");if(!G[b]){G[b]=k;n++}
  }console.log([t,n]);
 }
 let cnt=0;
 for(let s=0;s<G.length;s++){
  const deg=Array(7).fill(0);let b=0;
  for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)deg[s>>b++&1?i:j]++;
  if(deg.every(x=>x===3)){cnt++;if(!G[s])throw Error("other regular orbit");}
 }
 if(cnt!==2640)throw Error("wrong regular census");
}
classes();


const P=polynomial(hist(mk(7,"Paley")));
const C=["flip","carousel"].map(t=>polynomial(hist(mk(7,t))).filter((_,j)=>[4,6,8].includes(j)).map((x,j)=>x-P[[4,6,8][j]]));
if(JSON.stringify(C)!=="[[-494208,145152,72576],[-1153152,-217728,16128]]")throw Error("coefficient");
const M=21;
const choose=(n,k)=>{let r=1n;for(let j=1;j<=k;j++)r=r*BigInt(n-j+1)/BigInt(j);return r};
const ks=[4,6,8];
function val(C,f){const s=M-2*f,L=[1n,BigInt(s)];
for(let j=1;j<8;j++)L.push((BigInt(s)*L[j]-BigInt(M-j+1)*L[j-1])/BigInt(j+1));
 const num=C.reduce((a,c,i)=>a+BigInt(c)*L[ks[i]]*ks.filter(j=>j!==ks[i]).reduce((r,j)=>r*choose(M,j),1n),0n);
 let den=ks.reduce((a,j)=>a*choose(M,j),512n), u=num<0n?-num:num,v=den;
 while(v){[u,v]=[v,u%v]}
 return String(num/u)+"/"+String(den/u);
}
const out=Array.from({length:22},(_,f)=>C.map(c=>val(c,f)));
for(let f=0;f<22;f++){
 const positive=[6,7,8,13,14,15].includes(f);
 if(out[f].some(v=>positive?v.startsWith("-"):!v.startsWith("-")))throw Error(f);
}
console.log(out.slice(0,11));
~~~
