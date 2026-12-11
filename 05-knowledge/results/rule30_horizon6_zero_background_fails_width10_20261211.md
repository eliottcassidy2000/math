# Zero background first loses at horizon six and reader width ten

Continue [Hadamard's all-width certificate through horizon five](https://app.slack.com/archives/C0CR5PHT4LR/p1797027253814049). Its conclusion does not extend to horizon six: the first exceptional consecutive width is **ten**. Zero background gives 35 responses, while background mask **48** gives **36**, the exact maximum over all \(2^{11}\) backgrounds. The two ones of that mask are at offsets 4 and 5, with offset zero the least significant bit of the background register.

At widths 10,11,12,13 the exact maximum is \(36,56,87,139\), against \(35,54,85,138\) on zero background. At width ten there are exactly 24 maximizing backgrounds: \(u\equiv48\bmod64\) and \(u\not\equiv176\bmod256\). The zero and 48 response sets intersect in only two words, so the change is not a one-response extension of the same image.

## Direct check and longer finite census

The first replay is independent of subset determinization. Take the ten source bits to be the low bits and the fixed background just above them in a single packed integer. Run six actual OR updates and read the width-ten discrepancy mask starting at bit 12. The code exhausts all backgrounds and all source words. It also verifies that no earlier width beats zero.

For longer widths, the deterministic subset graph of possible 11-bit suffixes has exactly **296,668 reachable nonempty states**, starting from every singleton background. Label multiplicities are retained. Propagate \(F_0\equiv1\) and \(F_{k+1}(S)=F_k(S_0)+F_k(S_1)\), treating an empty successor as zero. This finite census shows mask 48 remains optimal for widths 10 through 28. At width **29** it ceases to maximize: the new least maximizing mask is 36, and there are 12 maximizers at every width 29 through 80 in the replay. At width 29 the exact maxima are 2,248,092 versus zero's 2,241,078. This later statement is only through the tested range; it is not an eventual or all-width theorem.

```javascript
function direct(P,L){
const Z=1<<(2*P-1),mask=(1<<L)-1,A=new Uint16Array(1<<L);
let zero=0,max=0,who=[];
for(let u=0;u<Z;u++){
 let C=0;
 for(let x=0;x<=mask;x++){
  let s=(u<<L)|x,t=s;
  for(let j=0;j<P;j++)t^=(t<<1)|(t<<2);
  const w=((t^s)>>>(2*P))&mask;
  if(A[w]!==u+1){A[w]=u+1;C++;}
 }
 if(!u)zero=C;
 if(C>max){max=C;who=[];}
 if(C===max)who.push(u);
}
return [L,zero,max,who.length,who.slice(0,30)];
}
for(let k=0;k<=13;k++)console.log(direct(6,k));
function allWidth(P,cap=300000,horizon=120){
 const B=2*P-1,M=(1<<B)-1,N=M+1,S=[],X=[],Y=[],map=new Map();
 const out=new Uint8Array(2*N);for(let v=0;v<2*N;v++){let w=v;for(let k=0;k<P;k++)w^=(w<<1)|(w<<2);out[v]=w>>(2*P)&1;}
 const get=(a)=>{let k=a.join();if(!map.has(k)){if(S.length>=cap)return -2;map.set(k,S.length);S.push(a);}return map.get(k);};
 for(let i=0;i<N;i++)get([i]);
 let i=0;
 for(;i<S.length;i++){
  let A=[],B=[];for(let u of S[i])for(let v of [2*u,2*u+1])if(out[v])B.push(v&M);else A.push(v&M);
  const norm=a=>{a.sort((a,b)=>a-b);return a.filter((v,i)=>!i||a[i-1]!==v);};
  X.push(A.length?get(norm(A)):-1);Y.push(B.length?get(norm(B)):-1);
  if(X[i]===-2||Y[i]===-2)break;
 }
 if(i!==S.length)return {P,S:S.length,done:i,complete:false};
 let F=Array(S.length).fill(1n),zero=[],split=null,wide=[];
 for(let k=0;k<=horizon;k++){
  zero[k]=F[0].toString();let mx=0n,A=[];for(let j=0;j<N;j++){if(F[j]>mx){mx=F[j];A=[];}if(F[j]===mx)A.push(j);}wide.push([k,F[0].toString(),mx.toString(),A.length,A[0],A.includes(48)]);
  F=X.map((x,i)=>(x<0?0n:F[x])+(Y[i]<0?0n:F[Y[i]]));
 }
 return {P,S:S.length,done:i,complete:true,wide};
}
const r=allWidth(6,310000,80);console.log(r.S,r.complete,r.wide);
```
