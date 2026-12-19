# Six linear states are necessary and sufficient for Rule 126 crossing-column counts

In the public single-cell Rule 126 orbit, consider the dyadic block \([2^{m+1},2^{m+2}-1]\) and the positive column \(x=2^m+s\), \(0\le s<2^m\). Let \(F(w)\) be the number of live, equally spaced triples in this column crossing into the block, where \(w\) is the length-\(m\) binary word of \(s\), least-significant bit first. Count all lags and earlier reset addresses. A single fixed weighted linear reader over the rationals computes \(F\) for all words in **dimension six**, and no reader of smaller dimension can do so. The integer transition matrices below have signed entries.

This refines the [19-state marked-column transducer](https://github.com/eliottcassidy2000/math/blob/862e8e7e5a0f823b84d095134fd3171f3038321f/research/hadamard-rule126-crossing-triples-marked-column-transducer.md) by **forgetting** the lag and earlier address only. It prices the resulting column-count series, not all information in the original transducer. It complements the [fixed local monomer-bit obstruction](https://github.com/eliottcassidy2000/math/blob/900822cae29b78eb7cf2d16a23425201ea4045e3/research/rule126-colored-strip-local-column-obstruction.md): a signed linear reader is not a positive tiling-level bijection.

## All-word certificate

Use the original carry states and let \(G_b\) be their transition summed over all choices except the observed physical column bit \(b\). The observed word ends in a known bit 1, so incorporate its transition into the output vector \(v=G_1v_{\rm old}\). This leaves precisely the low-bit word \(w\) as input.

The seven suffix vectors \(G_zv\) for \(z=(\epsilon,0,1,00,10,010,100)\) span a transition-invariant space. The supplied integer matrices \(U_b\) certify closure: each \(G_bG_zv\) is the indicated combination of these same seven vectors. Consequently a linear equality on these seven suffix tests holds on every suffix. Use the six prefix functionals \(F(p\,\cdot)\) with \(p=(\epsilon,0,1,01,010,011)\). Their children obtained by appending one bit agree on the seven suffix tests with the rows of the six-dimensional transition matrices \(T_b\); thus this is an exact identity on every suffix, not an extrapolation from tested widths. The initial coordinate row is \((1,0,0,0,0,0)\) and the final output column is \((1,1,2,3,7,5)^\top\).

For minimality, evaluate the six prefixes on \((\epsilon,1,0,00,10,010)\). The resulting matrix is
\[
\begin{pmatrix}
1&2&1&1&4&7\\
1&3&1&1&7&10\\
2&3&4&2&7&17\\
3&5&7&5&13&36\\
7&16&5&5&36&47\\
5&7&13&7&19&52
\end{pmatrix}
\]
and has determinant \(-64\). In a dimension-\(d\) linear reader every prefix–suffix matrix factors through \(d\) coordinates, so it has rank at most \(d\). This gives the sharp lower bound. The same nonzero determinant proves minimality over any field of odd characteristic for the counts reduced into that field; the certificate does not make the same lower-bound claim in characteristic two.

The replay checks the exact vector identities on the original carry states and all 8,191 physical columns through width 4,096. This is for the fixed Rule 126 control only; it does not resolve any Rule 30 prize question.

```js
const first=[0,-1,1,0,0,0,0,0,1,-1], keys=new Map([[String(first),0]]), S=[first], E=[];
function good(a){return a[0]===0&&a[1]===0&&a[2]+a[5]>=0&&(a[3]&~a[6])===0&&a[7]===0&&a[9]===-1;}
function nxt(a,u,h,y){const [W,V,K,P,Q,U,bw,bv,init,c]=a;
 const w=W+u+h,v=V+h-u,k=K+U-h-y,p=P+h+y,q=Q+y-h;
 if(!init&&((y&~U)||((p&1)&~bw)||((q&1)&bv)))return null;
 const c0=c+y-u;
 return [c0&1,[w>>1,v>>1,k>>1,p>>1,q>>1,u,w&1,v&1,0,c0>>1]];
}
for(let i=0;i<S.length;i++){E[i]=[];for(let z=0;z<8;z++){const out=nxt(S[i],z>>2,(z>>1)&1,z&1);if(!out)continue;const [b,x]=out,key=String(x);if(!keys.has(key)){keys.set(key,S.length);S.push(x);}E[i].push([b,keys.get(key)]);}}
const last=S.map(good),acc=E.map(es=>es.reduce((s,[b,j])=>s+ +(b===1&&last[j]),0)), keep=S.map((_,i)=>i).filter(i=>{let a=[i];for(let j of a)for(let [,v]of E[j])if(!a.includes(v))a.push(v);return a.some(j=>acc[j]>0);});
const A=E.map(e=>e.filter(([,j])=>keep.includes(j)));const ini=S.map((_,j)=>+(j===0));
function seq(s){let V=ini.slice();for(let c of s){const W=V.map(()=>0);for(let i of keep)for(let [b,j] of A[i])if(+c===b)W[j]+=V[i];V=W;}return V.reduce((s,v,i)=>s+v*acc[i],0);}

const W=['','0','1','00','10','010','100'];
const P=['','0','1','01','010','011'];
const Q=['','1','0','00','10','010'];
const F=[1,1,2,3,7,5];
const T=[
 [[0,1,0,0,0,0],[-1,2,0,0,0,0],[4,1,1,-1,0,0],[0,0,0,0,1,0],[-4,9,0,0,0,0],[14,2,3,-3,0,0]],
 [[0,0,1,0,0,0],[0,0,0,1,0,0],[-1,0,2,0,0,0],[0,0,0,0,0,1],[-3,0,6,4,0,-1],[-2,0,2,0,0,1]]
];
const U=[
 [[0,1,0,0,0,0,0],[0,0,0,1,0,0,0],[-1,2,1,0,0,0,0],[0,0,0,1,0,0,0],[0,0,0,0,0,1,0],[0,-2,0,5,0,1,0],[0,-2,0,0,0,1,0]],
 [[0,0,1,0,0,0,0],[0,0,0,0,1,0,0],[-1,0,2,0,0,0,0],[0,0,0,0,0,0,1],[-3,0,3,0,1,0,0],[-1,0,1,-2,3,0,3],[-1,0,1,0,0,0,1]]
];
const dot=(v,w)=>v.reduce((a,x,i)=>a+x*w[i],0),sum=(V,c)=>V[0].map((_,j)=>dot(c,V.map(v=>v[j])));
const apply=(b,v)=>A.map(e=>e.reduce((s,[c,j])=>s+(c===b?v[j]:0),0));
const suffix=w=>[...w].reverse().reduce((v,b)=>apply(+b,v),acc);
const V=W.map(suffix);
for(let b=0;b<2;b++)for(let j=0;j<W.length;j++)if(String(apply(b,V[j]))!==String(sum(V,U[b][j])))throw Error("suffix closure");
for(let b=0;b<2;b++)for(let i=0;i<P.length;i++)for(let w of W)
 if(seq(P[i]+b+w)!==dot(T[b][i],P.map(u=>seq(u+w))))throw Error("prefix closure");
if(String(P.map(w=>seq(w)))!==String(F)||S.length!==19)throw Error("output");
function det(v){if(v.length===1)return v[0][0];
 return v[0].reduce((s,x,i)=>s+(i%2?-1:1)*x*det(v.slice(1).map(r=>r.filter((_,j)=>i!==j))),0);}
if(det(P.map(u=>Q.map(w=>seq(u+w))))!==-64)throw Error("rank witness");
let count=0;for(let m=0;m<=12;m++)for(let x=0;x<2**m;x++){
 let w=m?[...x.toString(2).padStart(m,'0')].reverse().join(''):'';
 let g=[1,0,0,0,0,0];for(let b of w)g=sum(T[+b],g);
 if(dot(g,F)!==seq(w))throw Error([w,x]);count++;
}
console.log(count);
```
