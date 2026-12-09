function h(A){let n=A.length,M=(1<<n)-1,d=new Float64Array((M+1)*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let S=1;S<=M;S++)for(let i=0;i<n;i++)if(d[S*n+i])for(let P=A[i]&~S;P;P&=P-1){let a=31-Math.clz32(P&-P);d[(S|1<<a)*n+a]+=d[S*n+i]}return d.slice(M*n).reduce((x,y)=>x+y,0)}
function tour(D,l,r,on=true){let n=D.length+l+r+2,t=n-1,a=1+l,A=Array(n).fill(0);function edge(x,y){A[x]|=1<<y}for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let b=true;if(i===0&&j===t)b=!on;else if(i===0&&j===a||i===a&&j===t)b=false;else if(i>=a&&j<a+D.length)b=Boolean(D[i-a]>>(j-a)&1);if(b)edge(i,j);else edge(j,i)}return A}

// Run with Node.js. Direct adjacency DP, no cycle-packing expansion imported.
function need(x,msg){if(!x)throw Error(msg)}
function table(A){let n=A.length,M=(1<<n)-1,d=new Float64Array((M+1)*n),H=new Float64Array(M+1);H[0]=1;
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let S=1;S<=M;S++)for(let i=0;i<n;i++)if(d[S*n+i]){
  H[S]+=d[S*n+i];
  for(let P=A[i]&~S;P;P&=P-1){const a=31-Math.clz32(P&-P);d[(S|1<<a)*n+a]+=d[S*n+i]}
 }
 return {d,H,n,M}
}
function allSlots(H,x){let M=H.length-1,S=new Float64Array(M+1);S[0]=1;
 for(let j=0;j<x;j++){let R=new Float64Array(M+1);for(let m=0;m<=M;m++){let u=m;while(true){R[m]+=H[u]*S[u^m];if(!u)break;u=(u-1)&m}}S=R}return S
}
function cycles(A){let n=A.length,M=(1<<n)-1,d=new Float64Array((M+1)*n);d[n]=1;
 for(let S=1;S<=M;S+=2)for(let i=0;i<n;i++)if(d[S*n+i]){
  for(let P=A[i]&~S;P;P&=P-1){let j=31-Math.clz32(P&-P);d[(S|1<<j)*n+j]+=d[S*n+i]}
 }
 let z=0;for(let j=0;j<n;j++)if(A[j]&1)z+=d[M*n+j];return z
}
function converse(A){return A.map((_,u)=>A.reduce((acc,r,v)=>acc+((r>>u&1)<<v),0))}
function reorder(A,first){const p=[first,...A.map((_,i)=>i).filter(i=>i!==first)];return p.map(i=>p.reduce((sum,j,k)=>sum+((A[i]>>j&1)<<k),0))}
function marked(A,x,T=table(A)){const E=allSlots(T.H,x),R=table(converse(A));let ep=0,em=0,rp=0,rm=0;
 for(let S=1;S<=T.M;S+=2){const v=E[T.M^S];let sig=1;for(let q=S;q;q&=q-1)sig=-sig;
  ep+=T.d[S*T.n]*v;em+=sig*T.d[S*T.n]*v;
  rp+=R.d[S*T.n]*v;rm+=sig*R.d[S*T.n]*v
 }return [ep,em,rp,rm]
}
function pred(D,l,r,x){
 const T=table(D), I=T.M^1,k=l+r;
 const [E,e,R,r0]=marked(D,x,T), B=allSlots(T.H,x), Bp=allSlots(T.H,x+1), Bm=allSlots(T.H,x-1);
 return x**(k+2)*B[T.M]+x*((x+1)**k*(Bp[T.M]+Bp[I])+(x-1)**k*(Bm[I]-Bm[T.M]))
 +x**(r+1)*((x-1)*(x+1)**l*E+(x+1)*(x-1)**l*e)
 +x**(l+1)*((x-1)*(x+1)**r*R+(x+1)*(x-1)**r*r0)
}
let total=0;
for(let n=1;n<=5;n++){
 let es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
 for(let z=0;z<(1<<es.length);z++){
  let D=Array(n).fill(0);for(let i=0;i<es.length;i++){const [a,b]=es[i];if(z>>i&1)D[a]|=1<<b;else D[b]|=1<<a}
  const T=table(D),I=T.M^1,P=allSlots(T.H,2);const [E,,R]=marked(D,1,T);
  for(let [l,r] of [[1,1],[1,2],[2,1],[2,2]]){
   let U=tour(D,l,r),U0=tour(D,l,r,false), V=table(U);
   need(h(U0)===T.H[T.M]+2**l*E+2**r*R+2**(l+r)*P[I],"before");
   need(V.H[V.M]===T.H[T.M]+2**(l+r)*(P[I]+P[T.M]),"after");
   need(cycles(U0)===T.H[I]&&cycles(U)===T.H[I]+T.H[T.M],"cycles");
   for(let x=1;x<=3;x++)need(allSlots(V.H,x)[V.M]===pred(D,l,r,x),"slots "+x);
   total++
  }
 }
}
const y=[];
for(let l=1;l<=3;l++){let r=6-l,U=tour([0],l,r),W=reorder(U,1+l),V=table(W),P=allSlots(V.H,2),B=tour(W,1,1);const K=P[V.M]+P[V.M^1];
 need(K===12*2**6+10*3**6-2+2**(r+1)*(3**l-3)+2**(l+1)*(3**r-3),"second slope");
 need(h(U)===193&&cycles(U)===2&&h(B)===193+4*K,"second transfer");
 y.push([l,r,K,h(B)])
}
console.log(total+" labelled core/padding pairs; second moves: "+JSON.stringify(y));

const capacities = {"3":[2,4,1],"5":[2,4,9,3],"11":[6,12,8,17,7],"17":[2,4,9,19,39,15],"19":[6,12,8,17,39,15],"29":[6,4,8,19,39,79,31]};
for(const [q,D] of Object.entries(capacities)){need(h(D)===Number(q), 'strong capacity witness'); for(let i=0;i<D.length;i++)need(D[i]>>( (i+1)%D.length )&1, 'literal strong cycle');}
