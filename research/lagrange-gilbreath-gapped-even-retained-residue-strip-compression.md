# Binary lowbit compresses every gapped even retained strip

**PROVED, linear parity model.** This extends [the dyadic two-crossing formula](https://github.com/eliottcassidy2000/math/blob/f237ea299a5b1e6a0690496b9db5ce04ea360a42/research/nemenyi-gilbreath-dyadic-gapped-omission-interval-closure.md) using [the general exchange strip theorem](https://github.com/eliottcassidy2000/math/blob/833bd27b8ebbf9345e43ee41840f741d464d1642/research/heraclitus-gilbreath-gapped-omission-pascal-strip-ranks.md). Keep endpoints 0 and \(N\), allow omissions in an arbitrary set \(A\) of \(q\) interior sites, and take fixed order \(1\le m\le q\). Let \(S=N-m\) be even, \(g=\operatorname{lowbit}(S)\), and \(Q=S/g\).

1. Every strip rank is the sum of residue-block ranks modulo \(g\). Although \(g\) can be large, there are at most **five distinct interval types** to test for the exchange rank in each strip, and each block has at most \(Q\) columns and at most \(2Q\) potentially nonzero rows.
2. For any base omission set \(M\), write \(f(i)=i-\#\{x\in M:x>i\}\), and \(i_s=\min\{i:f(i)\ge s\}\). The base has exactly **\(2^{\operatorname{popcount}(S)}\) ones**, at \(i_s\) for submasks \(s\) of \(S\). Its path primitive is the union of disjoint intervals \([i_s,i_{s+g}-1]\) over submasks \(s\) of \(S-g\).
3. The same compression gives exact base membership in the direct sum of the strip row spaces. Cut the residue classes at the rounded boundary changes of every restricted primitive interval, in addition to the four strip boundaries. Thus a large power of two in the retained width does not force enumeration of all its residues.

## Proof

A strip has columns \(i\) in a contiguous interval \([a,b]\) and a contiguous feasible right-count row range \([l,u]\). Its entry is one iff \(i-r\) is a submask of \(S\). Every such difference is divisible by \(g\), so row and column residues must match. On residue \(t\), divide \(i-t\) and \(r-t\) by \(g\). This gives the same submask matrix with \(Q\) and the two intervals
\[
[\lceil(a-t)/g\rceil,\lfloor(b-t)/g\rfloor],\qquad
[\lceil(l-t)/g\rceil,\lfloor(u-t)/g\rfloor].
\]
Each of the four endpoints changes at most once as \(0\le t<g\), giving at most five groups of identical blocks. Weight the rank of a representative by the number of residues in its group. Legitimate strips have length at most \(S\), hence each representative has at most \(Q\) columns. A row can hit only if it is in the interval \(r'\in[i'_{\min}-Q,i'_{\max}]\). This gives at most \(2Q\) rows.

For the base, at an unmarked vertex Lucas selects \(f(i)\) in the submasks of \(S\); at a marked vertex it selects \(f(i)\) in the submasks of \(S+1\). Since \(S\) is even, the latter set is exactly the former set together with every submask plus one. The function \(f\) jumps by two at a marked vertex and one otherwise. Each threshold \(s\) contributes just its first crossing: either it hits \(s\) or it jumps to \(s+1\) at a mark. If it hits \(s\), a later hit on \(s+1\) has a unit jump and is unmarked, so is not selected by this threshold. Thresholds are separated by at least \(g\ge2\); the crossings are distinct. Sorting the thresholds pairs \(s,s+g\) because \(g\) is the lowest set bit, yielding the primitive intervals.

Finally the base adds one rank iff its primitive is nonzero outside the strips or lies outside one strip's row span. Inside a strip, restrict its primitive intervals to each residue class, then test them against the compressed block. The projected primitive is constant on each residue group once the endpoint changes of its intervals are included in the partition. This is a complete membership criterion, not just an upper bound.

## Replay

The code compares against literal coefficient ranks on all 4,779 eligible gapped patterns and orders through \(N=11\). The second example uses \(S=3\cdot2^{20}\) but representative strips of at most three columns.

```js
const sub=(a,b)=>a>=0&&b>=0&&!(a&b);
function literal(N,M){let v=0n;for(let i=0;i<=N;i++){
 const u=i-M.filter(x=>x>i).length,w=N-i-M.filter(x=>x<i).length;
 if(sub(u,w))v|=1n<<BigInt(i);
 }return v;
}
const rank=V=>{const B=new Map;for(let a of V)while(a){const k=a.toString(2).length;if(B.has(k))a^=B.get(k);else{B.set(k,a);break;}}return B;};
function calc(N,A,m){
 const S=N-m,g=S&-S,Q=S/g,M=A.slice(0,m),T=[];
 if(g<2)throw Error("even S only");
 const mod=x=>((x%g)+g)%g;
 function cross(t){let a=0,b=N;while(a<b){let x=(a+b)>>1,f=x-M.filter(y=>y>x).length;if(f<t)a=x+1;else b=x;}return a;}
 const D=S-g;for(let t=D;;t=(t-1)&D){T.push([cross(t),cross(t+g)-1]);if(!t)break;}
 let outside=T.reduce((z,[u,v])=>z+v-u+1,0),R=0, ok=true;
 for(let j=0;j+1<A.length;j++){
   let a=A[j],b=A[j+1]-1,l=Math.max(0,m-1-j),u=Math.min(m-1,A.length-j-2),I=[];
   for(let [x,y] of T){x=Math.max(x,a);y=Math.min(y,b);if(x<=y){I.push([x,y]);outside-=y-x+1;}}
   let F=[...new Set([0,g,mod(a),mod(b+1),mod(l),mod(u+1),...I.flatMap(([x,y])=>[mod(x),mod(y+1)])])].sort((x,y)=>x-y);
   for(let p=0;p+1<F.length;p++){
     let t=F[p],lo=Math.ceil((a-t)/g),hi=Math.floor((b-t)/g),rl=Math.ceil((l-t)/g),ru=Math.floor((u-t)/g);
     let V=[];
     for(let r=Math.max(rl,lo-Q);r<=Math.min(ru,hi);r++){let w=0n;for(let i=lo;i<=hi;i++)if(sub(i-r,Q-i+r))w|=1n<<BigInt(i-lo);V.push(w);}
     let B=rank(V),v=0n;
     for(let [x,y] of I)for(let i=Math.ceil((x-t)/g);i<=Math.floor((y-t)/g);i++)v|=1n<<BigInt(i-lo);
     R+=B.size*(F[p+1]-t);
     while(v){let b=B.get(v.toString(2).length);if(b===undefined){ok=false;break;}v^=b;}
   }
 }
 return [R+ +(outside>0||!ok),T];
}
let n=0;
for(let N=3;N<=11;N++)for(let s=1;s<1<<(N-1);s++){
 let A=Array.from({length:N-1},(_,j)=>j+1).filter((_,j)=>s>>j&1),V=Array.from({length:A.length+1},()=>[]);
 for(let u=1;u<1<<A.length;u++){let M=A.filter((_,j)=>u>>j&1);if((N-M.length)%2===0)V[M.length].push(literal(N,M));}
 for(let m=1;m<=A.length;m++)if((N-m)%2===0){let [r,T]=calc(N,A,m),z=0n;
  for(let [x,y] of T)z^=(1n<<BigInt(x))|(1n<<BigInt(y+1));
  if(r!==rank(V[m]).size||z!==literal(N,A.slice(0,m)))throw Error([N,A,m,r]);n++;}
}
const A=[1,2,3,5,6,7,9,12,15,19];
if(n!==4779||calc(20,A,8)[0]!==7||calc(3*1048576+8,A,8)[0]!==2)throw Error("replay");
```
