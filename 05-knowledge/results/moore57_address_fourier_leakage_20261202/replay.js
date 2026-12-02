"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
const inds=n=>Array.from({length:n},(_,i)=>i);
const mat=(n,m)=>inds(n).map(()=>Array(m).fill(0));
// Exact HS control, including rooted identity on the leaf layer.
const A=mat(50,50),link=(i,j)=>{A[i][j]=A[j][i]=1;};
for(const i of inds(5))for(const x of inds(5)){
 link(5*i+x,5*i+(x+1)%5);link(25+5*i+x,25+5*i+(x+2)%5);
 for(const j of inds(5))link(5*i+x,25+5*j+(x+i*j)%5);
}
const F=inds(50).filter(i=>A[0][i]).map(h=>inds(50).filter(j=>j!==0&&A[h][j]));
const B=F.flat().map(i=>F.flat().map(j=>A[i][j]));
const X=mat(7,7),T=mat(42,7);
for(let x=0;x<42;x++)for(let y=0;y<42;y++)if(B[x][y]){
 const a=Math.floor(x/6),b=Math.floor(y/6);
 const sx=x%6<3?1:-1,sy=y%6<3?1:-1;
 X[a][b]+=sx*sy;T[x][b]+=sy;
}
for(let i=0;i<7;i++)for(let j=0;j<7;j++){
 const q=inds(7).reduce((s,h)=>s+X[i][h]*X[h][j],0);
 const raw=T.reduce((s,r)=>s+r[i]*r[j],0);
 assert(6*raw-q===216*(i===j)-6*X[i][j]-q,"HS exact Gram");
}
const trace=inds(7).reduce((s,i)=>s+216-inds(7).reduce((t,j)=>t+X[i][j]**2,0),0);
let errors=0,upper=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){
 const e=(6-Math.abs(X[i][j]))/2;
 assert(Number.isInteger(e)&&!(e&1),"balanced control");
 errors+=e;upper+=8*e*(6-e);
}
assert(trace===upper,"HS strip cost");
const endpointRemainder=8*57%15,minTrace=endpointRemainder*(15-endpointRemainder);
const sign=Math.floor(minTrace*56**2/(8*54)/2)*2+2;
const binary=Math.ceil(7*sign/4),central=Math.ceil(3*sign/2);
const cyclic=Math.ceil(6*minTrace*56**2/(14*109));
const genericEight=Math.ceil(7*minTrace*56**2/(16*109));
const dot=(a,b)=>inds(3).reduce((s,j)=>s^((a>>j&1)&(b>>j&1)),0);
for(let d=1;d<8;d++)assert(inds(8).filter(c=>dot(c,d)).length===4,"binary Fourier count");
assert([minTrace,sign,binary,central,cyclic,genericEight].join()==="54,394,690,591,666,680","forcing floors");
console.log({HS:{errors,gramTraceScaledBy36:trace},sign,binary,central,cyclic,genericEight});
