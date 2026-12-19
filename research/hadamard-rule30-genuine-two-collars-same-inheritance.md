# Genuine two-sided collars and genuine inheritance do not fix the late Rule 30 phase vector

Work in the same ambient cut-row model as [Fermat's run language](fermat-rule30-zero-inheritance-run-language.md). The baseline is now the **actual** single-impulse row at a dyadic time N, not a symmetric or zero-inheritance row. Freeze the entire core with |j|<N−M and both genuine outer K-site collars, including their asymmetry. Here M<N is dyadic and K is positive. All the changed rows have exactly the baseline's inherited Rule 150 vector (even before taking phase parities).

For each allowed word of length M−K−3, write the guard 0010 and then the word on the right at addresses N−M through N−K, inclusive. Toggle each left partner if and only if the corresponding right bit had to change. The *difference from the baseline* is symmetric, although the row itself need not be. Every coefficient of the Rule 150 center kernel at a positive address equals its coefficient at the negative address, so the difference cancels at every inherited time. The guard and all variable cells are inside the final M address slots. At the first differing address j, the two inputs have identical right-hand guard and prefix. The run lemma blocks the right extreme path using just those right-hand bits; the left extreme path is additive regardless of the left prefix. Later differences cannot reach the center by time j. Consequently the center first differs at j. Earlier times in the same phase agree, and j+M lies beyond the read, proving phase-vector injectivity.

The family has the same growth rate 1.6663019373... per free address as the source language. This also allows any collar width proportional to M smaller than M, with the corresponding loss of free addresses. At N=64, M=32, K=16 there are 13 free addresses and **295 distinct phase vectors**, with all 32 real rim bits, the whole inner core, and all inherited center times fixed. To see why symmetry of the row itself would be too restrictive: on the actual orbit the second bit from the left is always 1, while the second bit from the right alternates, and is 0 at every even time. The first statement follows from OR next to the left boundary's 1; the second follows from XOR next to the right boundary's 1.

```js
const N=64,M=32,K=16,B=N-M+4,E=N-K+1,I=2*N;
function step(x,lin=false){return x.map((c,i)=>
  (x[i-1]??0)^(lin?(c^(x[i+1]??0)):(c|(x[i+1]??0))));}
let Y=Array(4*N+1).fill(0); Y[I]=1;
for(let t=0;t<N;t++)Y=step(Y);
function words(n,p=1){
 if(!n)return [''];const w=[];
 for(const r of p===1?[1,2,3]:[1,3])for(let d=1;d<=2;d++)
 if(r+d<=n)for(const s of words(n-r-d,d))w.push('1'.repeat(r)+'0'.repeat(d)+s);
 return w;
}
function read(x,lin){
 const full=[],b=Array(M).fill(0);
 for(let t=0;t<N;t++){full.push(x[I]);b[t%M]^=x[I];x=step(x,lin);}
 return (lin?full:b).join('');
}
const V=read(Y,true), seen=new Set;
for(const w of words(E-B)){
 const q=Y.slice(),z='0010'+w;
 for(let j=N-M;j<E;j++){const b=Number(z[j-(N-M)]),f=b^q[I+j];q[I+j]=b;q[I-j]^=f;}
 if(read(q,true)!==V)throw Error('inheritance');
 if(q.some((x,i)=>(Math.abs(i-I)<N-M||Math.abs(i-I)>=E)&&x!==Y[i]))throw Error('frozen region');
 seen.add(read(q,false));
}
if(seen.size!==295||words(E-B).length!==295||Y[I-N+1]!==1||Y[I+N-1]!==0)
 throw Error('census');
```

This is still an ambient statement: it does not construct a second actual single-impulse cut or settle a stationary-center prize. It says that exact local data from the actual orbit, even on both sides and coupled to the entire inherited center trace, are insufficient by themselves.
