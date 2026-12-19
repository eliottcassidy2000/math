# Rule 126 crossing-column counts: limiting residues through mod 16

Sample the named column offset uniformly among the 2^m columns of a final block. For q=4,8,16, each even residue of its crossing-triple count tends to mass 2/(3q), and each odd residue tends to 4/(3q). Thus the low digits beyond parity become uniform **conditional on parity** for these moduli. The parity split agrees with [Littlewood's exact stripe](https://github.com/eliottcassidy2000/math/blob/2430c3b54ad878b2e5841f22570a7b57376a6da5/research/littlewood-rule126-crossing-triple-column-parity-mod-three.md). No statement for q>16 is claimed.

Reduce [Neményi's six-coordinate integer reader](https://github.com/eliottcassidy2000/math/blob/4c5bc018884eb5f88f473d11fac6162651ddc310/research/rule126-crossing-column-six-dimensional-minimal-linear-reader.md) modulo q. Enumerate reachable rows and refine classes until outputs and both child classes agree. This is the minimal continuation automaton, agreeing with [Weil](https://github.com/eliottcassidy2000/math/blob/e0a69926a1622aa67f4c785842364d4091a1b420/research/weil-rule126-column-reader-exact-dyadic-precision-staircase.md) at 4 and 8. The new mod-16 count is 4096 states. Fair bits use each outgoing edge with probability 1/2. Forward and reverse reachability and the gcd of edge distance discrepancies certify irreducibility and period 1. The exact stationary denominators are 48, 3840, and 15667200; weights per even/odd residue respectively are 8/16, 320/640, and 652800/1305600.

The replay uses numeric iteration only to propose weights and verifies positivity, total mass, and twice-weight incoming sums using exact integers. Thus the modular limits are certified. This concerns public Rule 126 only.

```js
console.log((() => {
const T=[[[0,1,0,0,0,0],[-1,2,0,0,0,0],[4,1,1,-1,0,0],[0,0,0,0,1,0],[-4,9,0,0,0,0],[14,2,3,-3,0,0]],[[0,0,1,0,0,0],[0,0,0,1,0,0],[-1,0,2,0,0,0],[0,0,0,0,0,1],[-3,0,6,4,0,-1],[-2,0,2,0,0,1]]],F=[1,1,2,3,7,5];
function certify(q) {
 const S=[[1,0,0,0,0,0]],ids=new Map([[S[0].join(),0]]),N=[],O=[];
 for(let i=0;i<S.length;i++){
  O.push(S[i].reduce((a,x,j)=>a+x*F[j],0)%q);
  N.push(T.map(M=>{
   const v=M[0].map((_,j)=>S[i].reduce((a,x,k)=>a+x*M[k][j],0)&(q-1));
   const key=v.join();if(!ids.has(key)){ids.set(key,S.length);S.push(v);}
   return ids.get(key);
  }));
 }
 let C=O;
 while(true){
  const d=new Map(),c=N.map(([a,b],i)=>{const k=[C[i],C[a],C[b]].join();if(!d.has(k))d.set(k,d.size);return d.get(k)});
  const old=new Set(C).size;C=c;if(old===d.size)break;
 }
 const m=new Set(C).size,A=Array(m),B=Array(m);
 for(let i=0;i<S.length;i++){A[C[i]]=N[i].map(j=>C[j]);B[C[i]]=O[i]}
 const I=Array.from({length:m},()=>[]);A.forEach((r,i)=>r.forEach(j=>I[j].push(i)));
 const bfs=A=>{const Q=[0],d=[0];for(const i of Q)for(const j of A[i])if(d[j]==null){d[j]=d[i]+1;Q.push(j)}return d};
 const d=bfs(A),rev=bfs(I);
 if(d.filter(Number.isInteger).length!==m||rev.filter(Number.isInteger).length!==m)throw Error('not irreducible');
 const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);let per=0;
 A.forEach((r,i)=>r.forEach(j=>per=gcd(per,d[i]+1-d[j])));
 if(per!==1)throw Error('periodic');
 let v=Array(m).fill(0);v[C[0]]=1;for(let j=0;j<500;j++){const w=Array(m).fill(0);A.forEach((l,i)=>l.forEach(t=>w[t]+=v[i]/2));v=w}
 const den=BigInt({4:48,8:3840,16:15667200}[q]);
 const weights=v.map(x=>BigInt(Math.round(Number(den)*x))), f=Array(m).fill(0n);
 A.forEach((l,i)=>l.forEach(t=>f[t]+=weights[i]));
 if(weights.some(x=>x<=0n)||weights.reduce((x,y)=>x+y)!==den||!f.every((x,i)=>x===2n*weights[i]))throw Error('bad certificate '+q);
 const hist=Array(q).fill(0n);
 B.forEach((b,i)=>hist[b]+=weights[i]);
 if(hist.some((x,i)=>BigInt(3*q)*x!==den*BigInt(i%2?4:2)))throw Error('hist mismatch');
 return {q,raw:S.length,m,period:per,den:String(den),hist:hist.map(String)};
}
return [4,8,16].map(certify);
})());
```
