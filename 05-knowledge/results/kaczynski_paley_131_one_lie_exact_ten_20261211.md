# Ten adaptive reflected Paley probes are necessary and sufficient at 131 with one lie

This makes the [fixed-lie asymptotic](https://app.slack.com/archives/C0CR5PHT4LR/p1797032976078099) exact for the first Paley test here. An erasure can be assigned either binary answer for free, and there may also be one paid flip on a nonzero read. The optimal worst-case number to identify one of the 66 squared addresses is **ten**.

For the lower bound, fix a canonical answer for erased signs. For a given address and each placement of zero or one flipped answer in a depth-\(H\) binary protocol, follow that path; at an erasure an artificially flipped canonical answer is still allowed for free. The \(H+1\) paths are distinct (at the first differing flip), even when queries are adaptive. Pad early leaves with dummy questions. Different addresses must have disjoint transcripts, so \(66(H+1)\le2^H\). This rules out \(H=9\).

For the upper bound the two disjoint candidate sets are \(S\) (zero paid flips needed so far) and \(U\) (exactly one needed). Under a plus reply, keep \((S\cap(P\cup Z), (U\cap(P\cup Z))\cup(S\cap M))\), where \(P,Z,M\) are the positive, erased and negative masks. Swap \(P,M\) for minus. The state succeeds iff an allowed offset gives two successful successors; one remaining address is already decided. The same sphere lower bound conditional on the state prunes \((d+1)|S|+|U|>2^d\). At horizon ten the exact recursion below verifies both successors in all 568 visited nonterminal states of the successful search. Signs use squared addresses and there is no assumption about which candidate, if any, erases.


```js
function go(p,H){
 const n=(p+1)>>1,C=Array(p).fill(-1);C[0]=0;for(let j=1;j<n;j++)C[j*j%p]=1;
 const B=Array.from({length:n-1},(_,j)=>{let t=j+1,P=0n,M=0n,Z=0n;for(let a=0;a<n;a++){let x=C[(t*t-a*a+p*p)%p],b=1n<<BigInt(a);if(x>0)P|=b;if(x<0)M|=b;if(x===0)Z|=b;}return [t,P,M,Z];});
 const pop=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};let seen=new Map(),choice=new Map();
 function rec(S,U,d){if(pop(S|U)<=1)return true;if(!d||pop(S)*(d+1)+pop(U)>2**d)return false;
 let key=`${S}/${U}/${d}`;if(seen.has(key))return seen.get(key);let A=[];
 for(let [t,P,M,Z] of B){let X=S&(P|Z),XX=(U&(P|Z))|(S&M),Y=S&(M|Z),YY=(U&(M|Z))|(S&P);let b=d*pop(X)+pop(XX),c=d*pop(Y)+pop(YY);if(b>2**(d-1)||c>2**(d-1))continue;A.push([Math.max(b,c),b+c,t,X,XX,Y,YY]);}
 A.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);for(let [,,,X,XX,Y,YY] of A){if(rec(X,XX,d-1)&&rec(Y,YY,d-1)){seen.set(key,true);choice.set(key,A.find(q=>q[3]===X&&q[4]===XX&&q[5]===Y&&q[6]===YY)[2]);return true;}}seen.set(key,false);return false;}
 let S=(1n<<BigInt(n))-1n;const ok=rec(S,0n,H);return {H,ok,n,states:seen.size,cert:choice.size};
}
const v=go(131,10); if(!v.ok||v.n!==66||v.states!==568||v.cert!==568) throw Error('certificate');
```
