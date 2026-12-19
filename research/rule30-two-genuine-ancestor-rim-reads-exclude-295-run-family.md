# Two earlier left-rim cells exclude the 295 Rule 30 run alternatives

Start with [Hadamard's 295 ambient alternatives](https://github.com/eliottcassidy2000/math/blob/31d3952b056b3d73f594cdc83b38f25e95f5f318/research/hadamard-rule30-genuine-two-collars-same-inheritance.md) at the singleton cut at time 64. They match the two genuine 16-site collars, the inner core, and all inherited Rule 150 center times. Demand compact Rule 30 ancestors inside [−(64−k),64−k] at reverse depth k. These are support conditions, not a singleton initial-condition promise.

Every alternative has one compact parent; 14 have six; none has thirteen. Use (k,j) for depth backward and zero-based offset from the predecessor's left rim. After demanding six compact parents, exactly three pairs of observations from the earlier collars reject all alternatives: (4,14)+(6,14), (5,15)+(6,13), and (6,13)+(6,14). No single such observation works. Five steps do not suffice even with every collar read; at seven steps, the one observation (7,14) suffices. These are bounds for distinguishing the nominal cut from this family, not for decoding general rows.

The rightmost disagreement of two finitely supported Rule 30 rows advances right by one exactly, because it serves as the left input at the new rightmost disagreement and the other two inputs agree there. So older right collars automatically match whenever a compact predecessor exists. To check existence and uniqueness when the output q is supported in [−r,r], set p(r)=p(r+1)=0 and run p(i−1)=q(i) XOR (p(i) OR p(i+1)) for i from r down to −r. A predecessor in [−r+1,r−1] exists exactly when p(−r) and p(−r−1) vanish. Extending by zeros then gives all other equations. The replay also forward-checks every accepted ancestor.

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
function back(x,r) {const y=Array(x.length).fill(0);
 for(let p=I+r;p>=I-r;p--) y[p-1]=x[p]^(y[p]|y[p+1]);
 if(y[I-r]||y[I-r-1])return null;
 if(step(y).some((v,i)=>v!==x[i]))throw Error("forward check");
 return y;
}
const arrays=[];
let genuine=[Array(4*N+1).fill(0)];genuine[0][I]=1;for(let t=0;t<N;t++)genuine.push(step(genuine[t]));
for(const w of words(E-B)){
 const q=Y.slice(),z='0010'+w;
 for(let j=N-M;j<E;j++){const b=Number(z[j-(N-M)]),f=b^q[I+j];q[I+j]=b;q[I-j]^=f;}
 let rows=[q];
 for(let k=1;k<=13;k++){let y=back(rows.at(-1),N-k+1);if(!y)break;rows.push(y);}
 arrays.push({w,rows});
}
function screen(k){
  const A=arrays.filter(v=>v.rows.length>k), F=(1<<A.length)-1, ss=[];
  for(let t=1;t<=k;t++)for(let j=0;j<K;j++){
    const i=I-N+t+j;let m=0;
    for(let a=0;a<A.length;a++)if(A[a].rows[t][i]!==genuine[N-t][i])m|=1<<a;
    ss.push([t,j,m]);
  }
  const one=[],two=[],surv=[];
  for(let i=0;i<ss.length;i++){
    if(ss[i][2]===F)one.push(ss[i].slice(0,2));
    for(let j=i+1;j<ss.length;j++)if((ss[i][2]|ss[j][2])===F)two.push([...ss[i].slice(0,2),...ss[j].slice(0,2)]);
  }
  for(let i=0;i<A.length;i++)if(!ss.some(s=>s[2]>>i&1))surv.push(A[i].w);
  return {one,two,surv};
}
const expected=[295,295,210,166,80,22,14,8,5,2,1,1,1,0];
if(String(expected.map((_,k)=>arrays.filter(x=>x.rows.length>k).length))!==String(expected))throw Error("ancestors");
if(String(screen(5).surv)!=="1011010101110,1100101001110")throw Error("five");
const s=screen(6);
if(s.one.length||String(s.two)!=="4,14,6,14,5,15,6,13,6,13,6,14")throw Error("six");
if(String(screen(7).one)!=="7,14")throw Error("seven");
```

This finite certificate does not constrain the stationarily sampled center at unbounded times.
