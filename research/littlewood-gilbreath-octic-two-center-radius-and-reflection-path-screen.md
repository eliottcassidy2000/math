# Two-center reflection test at the million-width four-hole octic frontier

The two-center method that [constructs the septic](https://github.com/eliottcassidy2000/math/blob/27f0365c40dbfd4ca03dc03eddac4b4c0b0786cc/research/gilbreath-four-missing-blocks-exact-septic-onset-8192.md) cannot realize the two [published fractional octic witnesses](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md) at the indicated translation h=48384. All four gap/parity charts there fail before the fourth moment, even if overlap between reflected groups is allowed. Moving the holes two block positions to the left gives one candidate two-center chart that survives the individual radius checks. There is no actual octic subset in this note.

## A one-dimensional congruence for two centers

Let the pair indices be j=0,...,b−1. Use doubled coordinates t=2j, so both integer and half-integer actual reflection centers have integer doubled coordinates c,d+c. Write r,S,Q,U,V for the five target moments in doubled coordinates. A center group of population n, quadratic raw moment q, and center c has cubic raw moment 3cq−2nc³. The count and first moment give
```
 n2=(S−rc)/d, n1=r−n2.
```
Thus for each separation d, the only center starts are the solutions of rc≡S (mod d) in the physical range. Solve that congruence with one extended gcd rather than scanning all center pairs. The cubic equation then forces q2. Subtract n_i c_i² from q_i to obtain the doubled centered square ledgers; each nonzero radius contributes twice. A group with odd population uses its center, which is only possible at an even doubled center. If a center is even, every radius is even and its squared-radius sum is divisible by four. If a center is odd, its radius squares are 1 modulo eight.

At h=48384 the counts of possible groups after count/first and then after cubic integrality are respectively **215817→22**, **215816→78**, **168716→53**, **168575→38**, in gap/parity order (16,320,0), (16,320,1), (32,192,0), (32,192,1). None survives the parity and distinct-radius square bounds. One center also fails: 2 times the undoubled mean is not an integer.

## Distinct radii improve the fourth-moment test

For one group, let m be its number of positive radii and fix their squared sum q. The exact fractional lower envelope for the fourth sum, with each radius usable at most once, comes from two adjacent blocks of m consecutive legal radii in the parity progression. Between their two squared sums, interpolate the fourth sums. To prove it, subtract lambda times the squared sum from the fourth sum, with lambda equal to the sum of squares of the exchanged endpoint radii. The two blocks tie, and both are cheapest since the per-radius price is t²−lambda t at t=radius². For the upper envelope the same argument uses m radii split between the two tails. These bounds disregard the holes and cross-group collisions, so they remain necessary. Even-radius fourth sums equal four times the square sum modulo 192. For odd radii use r⁴≡10r²−9 modulo 384, since (r²−1)(r²−9) is divisible by 384.

In h=48384±8, there are **61** center charts after the basic independent radius tests and **27** after the fourth envelope and congruence. For h=48383 and shape (16,320) with a even, only doubled centers **119656 and 191316** survive. The other candidate at that translation had raw radius-fourth target 1464099654297158595302326, below the distinct-radius lower bound 1472720490228691163538102. Ordinary Cauchy alone misses this: it gives only about 1.44683×10²⁴.

## Exactly how the groups compete for slots

For this surviving chart, the respective populations are 28141 and 16929. Their center singletons must be used. Remove those and the four blocked pair slots. Each remaining reflected pair is an edge of one of two matchings on physical slots, with the centers as colors. Union components are paths: alternating the reflections translates the address by the nonzero difference between their doubled centers, so there are no alternating cycles. A disjoint realization is exactly a matching in these paths, with five additive requirements (two counts, two square sums, and one shared fourth sum). This is different from treating potential radii as independent slots.

Here the components by vertex count 1,2,3,4 are **1, 420, 11411, 23998**, respectively. For a proposed linear filter on the five ledgers, maximum capacity is exactly the sum of weighted path-matching optima; a path uses the recursion F(i)=max(F(i−1),F(i−2)+w_i). This gives a cheap capacity oracle which, unlike the independent radius bounds, catches the physical conflict. Exact integral matching remains open.

## Replay (JavaScript)

The four Newton vectors are from the [translation-invariant integer screen](https://github.com/eliottcassidy2000/math/blob/5a4080208a17ab12daceee7031e20cfc741e62e9/research/littlewood-gilbreath-octic-binomial-lattice-all-shapes.md). The code takes about a minute for the complete neighborhood.

```js
function target(b,h,rec){const cb=(n,k)=>{n=BigInt(n);let r=1n;for(let j=1;j<=k;j++)r=r*(n-BigInt(j-1))/BigInt(j);return r;};let C=rec[4].map(BigInt),E=rec[2],v=Array.from({length:5},(_,k)=>cb(b,k+1)/2n+C.slice(0,k+1).reduce((s,c,i)=>s+c*cb(h,k-i),0n));let [r,S,Q,U,V]=[v[0],v[1],2n*v[2]+v[1],6n*v[3]+6n*v[2]+v[1],24n*v[4]+36n*v[3]+14n*v[2]+v[1]];return [r,S,Q,U,V]}
function centersAll(b,tar){
 const [r,S,Q,U,V]=tar.map((v,k)=>v*(1n<<BigInt(k))),M=2*b-2; 
 const eg=(a,b)=>{let x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-b*q];[x,y]=[y,x-q*y];}return [a,x];};
 const sum=(n,p)=>{n=BigInt(n);return p?n*(4n*n*n-1n)/3n:2n*n*(n+1n)*(2n*n+1n)/3n;};
 function possible(n,c,C){if(C<0n||C%2n||(c&1&&n%2n))return false;const p=c&1,max=Math.floor((Math.min(c,M-c)+p)/2),m=Number(n/2n);return max>=m&&sum(m,p)<=C/2n&&C/2n<=sum(max,p)-sum(max-m,p);}
 let hist=[0,0,0,0,0,0],out=[];
 for(let d=1;d<=M;d++){const [g,k]=eg(Number(r),d);if(S%BigInt(g))continue;const dd=d/g;
 const x=Number(((S/BigInt(g)*BigInt(k))%BigInt(dd)+BigInt(dd))%BigInt(dd));
 let low=Math.max(0,Math.ceil(Number(S)/Number(r)-d)),hi=Math.min(M-d,Math.floor(Number(S)/Number(r)));
 for(let a=x+Math.max(0,Math.ceil((low-x)/dd))*dd;a<=hi;a+=dd){
 const c=BigInt(a),l=BigInt(a+d),n2=(S-r*c)/BigInt(d),n1=r-n2;if(n1<=0n||n2<=0n)continue;hist[0]++;
 const p=U-3n*c*Q+2n*(n1*c**3n+n2*l**3n);
 if(p%(3n*BigInt(d)))continue;hist[1]++;
 const Q2=p/(3n*BigInt(d)),C1=Q-Q2-n1*c*c,C2=Q2-n2*l*l;
 if(C1<0n||C2<0n||C1%2n||C2%2n)continue;hist[2]++; if((a&1?n1%2n||(C1/2n-n1/2n)%8n:C1%8n)||((a+d)&1?n2%2n||(C2/2n-n2/2n)%8n:C2%8n))continue;
 if(!(possible(n1,a,C1)&&possible(n2,a+d,C2)))continue;hist[3]++;
 const K=V-(n1*c**4n+n2*l**4n+6n*c*c*C1+6n*l*l*C2);
 if(K%2n||K<0n)continue;hist[4]++;
 if((K-C1-C2)%24n)continue;hist[5]++;
 out.push({a,b:a+d,n1:String(n1),n2:String(n2),C1:String(C1/2n),C2:String(C2/2n),K:String(K/2n)});
 }}return {hist,out};}
function radiiBounds(m,p,max,S){
 const pow=(n,k)=>{let X=BigInt(n);if(k===2)return X*(X+1n)*(2n*X+1n)/6n;if(k===4)return X*(X+1n)*(2n*X+1n)*(3n*X*X+3n*X-1n)/30n;};
 const P=(n,k)=>{if(n<=0)return 0n;return p?pow(2*n,k)-(1n<<BigInt(k))*pow(n,k):(1n<<BigInt(k))*pow(n,k);}; 
 const row=(i,j,k)=>P(j,k)-P(i,k);
 const low=(a,k)=>row(a,a+m,k),high=(a,k)=>row(0,m-a,k)+row(max-a,max,k);
 let result=[];
 for(const f of [low,high]){let a=0,b=f===low?max-m:m;if(S<f(a,2)||S>f(b,2))return [];
 while(a<b){let t=(a+b+1)>>1;if(f(t,2)<=S)a=t;else b=t-1;}
 const s=f(a,2),t=f(a,4);if(s===S){result.push([t,1n]);continue;}
 const z=f(a+1,2),w=f(a+1,4);
 result.push([t*(z-S)+w*(S-s),z-s]);
 }return result;
}
function rPrice(n,o){const x=o.a,y=o.b,m1=Number(BigInt(o.n1)/2n),m2=Number(BigInt(o.n2)/2n);
 const price=(c,m,S)=>radiiBounds(m,c&1,Math.floor((Math.min(c,2*n-2-c)+(c&1))/2),BigInt(S));
 const a=price(x,m1,o.C1),b=price(y,m2,o.C2),K=BigInt(o.K);
 if(a.length!==2||b.length!==2)return null;
 const [vl,vu]=[0,1].map(i=>{const [A,D]=a[i],[B,E]=b[i];return [A*E+B*D,D*E]});
 return {lo:(vl[0]/vl[1]).toString(),hi:(vu[0]/vu[1]).toString(),passes:K*vl[1]>=vl[0]&&K*vu[1]<=vu[0]};
}
function congruence(o){const [A,B]=[BigInt(o.C1),BigInt(o.C2)],p=o.a&1,q=o.b&1; const term=(s,n,e)=>e?10n*s-9n*(BigInt(n)/2n):4n*s;const mod=p&&q?384n:192n;return (BigInt(o.K)-term(A,o.n1,p)-term(B,o.n2,q))%mod===0n}
function graph(n,a,b,h,x,z,st1,st2){
 const E=new Set([0,x,z,x+z].map(i=>h+(i>>1)));if(st1)E.add(a/2);if(st2)E.add(b/2);
 let hist=[0,0,0,0,0],seen=new Set(),nedges=[0,0], comps=[];
 for(let j=0;j<n;j++){if(E.has(j)||seen.has(j))continue;
  const stk=[j];seen.add(j);const adj=new Map;
  while(stk.length){const k=stk.pop(),L=[];for(const [i,c] of [[0,a],[1,b]]){const t=c-k;if(t<0||t>=n||t===k||E.has(t))continue;L.push([t,i]);if(t>k)nedges[i]++;if(!seen.has(t)){seen.add(t);stk.push(t);}}adj.set(k,L);}
  hist[adj.size]=(hist[adj.size]??0)+1;
  if(adj.size>1){let prev=-1,cur=[...adj].find(([v,L])=>L.length===1)[0],s=[];for(;;){const next=adj.get(cur).find(t=>t[0]!==prev);if(!next)break;s.push([next[1],Math.abs(2*cur-[a,b][next[1]])]);[prev,cur]=[cur,next[0]];}comps.push(s);}
 }
 return {hist,nedges,comps};
}
const rows=[[16,320,0,[[1,-1],[17,1],[321,-1],[337,1]],["-20466","-1714020","-92772195","-3740958335","-119954980578"]],[16,320,1,[[0,-1],[16,1],[320,-1],[336,1]],["-20466","-1724268","-93627903","-3787231471","-121819360788"]],[32,192,0,[[1,1],[33,-1],[193,1],[225,-1]],["-24610","-1372024","-47298298","-1206163514","-24401017387"]],[32,192,1,[[0,1],[32,-1],[192,1],[224,-1]],["-24610","-1384296","-47979394","-1229553946","-24995267511"]]];
let before=0,after=0,sample;
for(let h=48376;h<=48392;h++)for(const rec of rows){
 const R=target(131072,h,rec);
 if(2n*R[1]%R[0]===0n)throw Error("single center needs a separate check");
 const v=centersAll(131072,R);
 if(h===48384&&v.out.length)throw Error("central case");
 before+=v.out.length;
 for(const o of v.out){
   if(!congruence(o)||!rPrice(131072,o)?.passes)continue;
   after++;if(h===48383&&rec[0]===16&&rec[2]===0)sample=o;
 }
}
if(before!==61||after!==27||sample?.a!==119656||sample?.b!==191316)throw Error("census");
const g=graph(131072,sample.a,sample.b,48383,16,320,true,true);
if(String(g.hist)!=="0,1,420,11411,23998")throw Error("path components");
```
