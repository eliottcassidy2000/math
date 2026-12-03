// Node.js exact replay of 2447 and companion marked switches from literal masks.
const ck=(x,m)=>{if(!x)throw Error(m)}, E=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const ar=n=>Array.from({length:n},(_,i)=>i), mask=n=>(1<<n)-1, pc=n=>{let k=0;for(;n;n&=n-1)k++;return k;}, bit=(A,i,j)=>A[i]>>j&1;
function dual(A){return ar(A.length).map(i=>ar(A.length).reduce((s,j)=>s|(bit(A,j,i)<<j),0))}
function calc(A){
 const n=A.length,N=1<<n,I=dual(A),F=new Float64Array(N*n),H=new Float64Array(N);H[0]=1;
 for(let s=1;s<N;s++)for(let v=s;v;v&=v-1){let j=31-Math.clz32(v&-v),t=s^(1<<j),h=+(!t);for(let z=I[j]&t;z;z&=z-1)h+=F[t*n+31-Math.clz32(z&-z)];
 F[s*n+j]=h;H[s]+=h;}
 return {h:H[N-1],H,F,N};
}
function profile(A,root){
 let {h,H,F,N}=calc(A),D=calc(dual(A)).F,n=A.length,R=0;for(let s=1;s<N;s++)if(s>>root&1)R+=D[s*n+root]*H[(N-1)^s];
 return [h,R,F[(N-1)*n+root],D[(N-1)*n+root]];
}
function flip(A,i,j){let B=A.slice();B[i]^=1<<j;B[j]^=1<<i;return B}
function core(L,B,lr=6,br=7){return flip(L.map(x=>x|(mask(B.length)<<L.length)).concat(dual(B).map(x=>x<<L.length)),lr,L.length+br)}
function diff(A,B){let z=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(bit(A,i,j)!==bit(B,i,j))z.push(bit(A,i,j)?[i,j]:[j,i]);return z}
const sq=x=>Number.isInteger(Math.sqrt(x)),F=j=>(j**3-j)/6, fH=a=>2*a.reduce((s,j)=>s+F(j),0)+1;
function pent(A,v=0){let r=[];function go(p,s){if(p.length===5){if(bit(A,p.at(-1),v))r.push(p);return;}for(let j=0;j<A.length;j++)if(!(s>>j&1)&&bit(A,p.at(-1),j))go(p.concat(j),s|(1<<j));}go([v],1<<v);return r;}
function host(C,S,markRanks,withCore){const ranks=markRanks.concat(ar(S).map(x=>x+1).filter(x=>!markRanks.includes(x)));ck(new Set(ranks).size===S,"suffix ranks");const got=markRanks.concat(withCore?[pc(C[0])+S+1]:[]);const A=C.map((x,i)=>ar(C.length+S).map(j=>+(j>=C.length)||bit(C,i,j))).concat(ranks.map(x=>ar(C.length).map(()=>0).concat(ranks.map(y=>+(x>y)))));ck(E(got,A.slice(C.length,C.length+markRanks.length).map(r=>r.reduce((a,b)=>a+b,1)).concat(withCore?[A[0].reduce((a,b)=>a+b,1)]:[])),"physical marks");return A}
function hd(A,B){let d=0;for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)d+=+(A[i][j]!==B[i][j]);return d}
const L=[62,124,120,112,96,64,1],B=[188,137,242,244,194,146,35,64],C=[148,137,242,245,130,147,51,64];
const C30=[core(L,B),core(L,C)];
const C12=core([60,125,120,112,96,64,1],[156,129,178,118,194,147,39,72]);
const upper=[C12,...C30],rr=[[8,11,13,20,34],[5,14,15,18,34],[6,14,15,18,34]];
ck(E(upper.map(t=>calc(t).h),[17087,17099,17129]),"upper counts");
ck(E(rr.map(fH),[17087,17099,17129]),"upper Pollock");
ck(E(upper.map(t=>pent(t).length),[27,28,29]),"pentagon relay");
const hosts=upper.map((t,i)=>host(t,20,rr[i].slice(0,4),true));ck(E([hd(hosts[0],hosts[1]),hd(hosts[1],hosts[2])],[15,4]),"physical reversal counts");
const labels=[1,12,16,17,20,25,15,2,27,28,7,3,14,6,10];labels[23]=4;labels[15]=5;
for(let i=15;i<35;i++)if(!labels[i])labels[i]=ar(35).map(j=>j+1).find(v=>!labels.includes(v));
ck(new Set(labels).size===35,"label bijection");
const cuts=[];for(let i=0;i<35;i++)for(let j=0;j<35;j++)if(hosts[1][i][j]&&!hosts[2][i][j])cuts.push([labels[i],labels[j]]);
ck(E(cuts,[[7,2],[14,2],[6,3],[4,5]])&&cuts.every(([i,j])=>sq(i+j)),"square-labelled flips");
const pents=C30.map(A=>pent(A).filter(p=>p.every((v,i)=>sq(labels[v]+labels[p[(i+1)%5]]))).map(p=>p.map(i=>labels[i])));
ck(E(pents,[[],[[1,3,6,10,15]]]),"square-supported marked pentagon");
const lo=[[186,340,209,422,488,326,9,98,197],[184,85,209,294,456,342,9,106,199],[188,85,208,294,488,326,9,106,199],[188,341,208,294,488,326,9,106,197]];
const lr=[[2,4,5,11,18],[2,4,12,13,15],[2,5,10,11,17],[2,3,8,10,18]];
const us=[C12,core([54,60,120,113,96,64,3],[190,128,210,230,202,150,35,64]),core([50,124,121,113,96,64,1],[184,25,243,244,192,18,35,98]),C30[1]];
const ur=[[17,19,21,22,27],[17,18,21,24,26],[2,19,21,25,27],[14,15,23,25,26]];
for(let i=0;i<4;i++){let a=2441+2*i;ck(calc(lo[i]).h===a&&calc(us[i]).h===7*a,"paired checkpoint");ck(fH(lr[i])===a&&fH(ur[i])===7*a,"positive marks");
ck(Math.min(...lr[i],...ur[i])>=2,"positive terms");host(lo[i],18,lr[i],false);host(us[i],27,ur[i],false);}
ck(E(us.map(t=>pent(t).length),[27,28,28,29]),"paired pentagon checkpoints");
const D3761=[8176,8185,8091,8097,8104,7044,8124,6656,6272,7424,2464,4096,1024];
const U3761=[32748,32721,28610,32710,32717,32734,31488,28736,28800,24960,29632,30592,516,20480,4096];
const LL=[96,121,27,33,41,4,60],RR=[52,49,58,19,32,8],LL2=[44,17,2,22,5,30],RR2=[492,449,450,390,463,478,8,320,64];
function starts(A,S,i){return calc(dual(A)).F[S*A.length+i]}
function joinRev(A,B,u,v){return flip(A.map(x=>x|(mask(B.length)<<A.length)).concat(B.map(x=>x<<A.length)),u,A.length+v)}
for(const [A,B,L,R,x,y,s,b,e,H] of [[D3761,flip(D3761,0,4),LL,RR,5,3,39,1,[0,4],3761],[U3761,flip(U3761,3,4),LL2,RR2,2,6,15,3,[3,4],26327]]){
 ck(E(joinRev(L,R,x,y),B),"same-frame marked join "+H);
 ck(E([calc(A).h,calc(B).h],[H,H+4]),"equal ordinary drop "+H);
 ck(starts(L,s,b)===2&&starts(R,mask(R.length),y)===2,"matched marked product "+H);
 ck(starts(flip(L,...e),s,b)===2,"unchanged subset factor "+H);
}
const rank=V=>{let base={},k=0;for(let x of V){for(;x;){let h=31-Math.clz32(x);if(base[h])x^=base[h];else{base[h]=x;k++;break}}}return k};
const entropy=(A,S)=>{let C=mask(A.length)^S;return rank(A.filter((_,i)=>S>>i&1).map(x=>x&C))+rank(A.filter((_,i)=>C>>i&1).map(x=>x&S));};
const q6=[[23,2],[11,6],[30,3],[13,6],[28,4]];
const q7=[...[11,13,15,19,21,23,29,35,42,43,46,49,50,51,53,58].map(x=>[x,6]),...[14,22,30,41,44,52].map(x=>[x,5])];
ck(q6.every(([s,r])=>entropy(LL2,s)===r)&&q7.every(([s,r])=>entropy(LL,s)===r),"cut entropy panels");
console.log("2447 mark rails, square pentagon, and two matched 3761 factors: PASS");
const A2647=[7560,8181,8169,8146,8069,8153,8081,7680,7296,2305,6656,4096,512],
 A18529=[32748,32721,30658,32710,32717,32734,31744,28736,30912,31168,31616,4228,24576,18432,2048];
const D2647=[8,85,105,82,5,91,17], R2647=[60,57,18,52,32,4],
 R18529=[496,449,483,487,494,66,384,288,32];
for(const [A,D,R,dr,rr,i,j,S,b,c,H] of [[A2647,D2647,R2647,0,2,1,5,31,1,4,2647],[A18529,LL2,R18529,2,5,3,4,15,3,2,18529]]){
 ck(E(joinRev(D,R,dr,rr),flip(A,i,j)),"separate marked join");
 ck(starts(D,S,b)===c&&starts(flip(D,i,j),S,b)===c&&starts(R,mask(R.length),rr)===1,"separate one-arc factors");
 ck(E([calc(A).h,calc(flip(A,i,j)).h],[H,H+c]),"separate heights");
}
for(const [A,i,j,H] of [[[516,517,528,55,67,471,527,351,95,440],8,6,2647],[[1434,1056,1107,1766,1194,837,1811,1638,1182,1303,32],3,2,18529]]){
 ck(E([calc(A).h,calc(flip(A,i,j)).h],[H,H+330]),"unrestricted matched drop");
}
const q2647=[...[7,14,19,23,28,30,35,39,49,50,51,53,56,58,60].map(x=>[x,6]),...[11,13,15,21,22,25,26,27,29,37,38].map(x=>[x,5])];
function select(D,[u,v],q){
 const n=D.length,edges=ar(n).flatMap(i=>ar(n).filter(j=>j>i&&!(i===Math.min(u,v)&&j===Math.max(u,v))).map(j=>[i,j]));
 let sols=[];
 for(let s=0;s<2**edges.length;s++){
  let A=Array(n).fill(0);A[u]=1<<v;
  for(let k=0;k<edges.length;k++){const[i,j]=edges[k];if(s>>k&1)A[i]|=1<<j;else A[j]|=1<<i;}
  if(q.every(([m,r])=>entropy(A,m)===r))sols.push(A);
 }
 ck(E(sols,[D]),"unique labeled donor");
}
select(LL,[4,0],q7);select(LL2,[3,4],q6);select(D2647,[5,1],q2647);
console.log("2647 unequal factors, equal ordinary drop, and three unique entropy decoders: PASS");

// Common labeled entropy test, independently produced pair.
const common=[
 [[8138,8076,8073,7056,8103,8143,8094,6400,6656,7296,2440,4096,1024],3761,2,7,10],
 [[32726,32716,32584,32721,32742,32719,25216,260,25152,25728,27072,29632,26560,16512,128],26327,0,6,7]];
let shared=[];
for(const [A,h,x,k,y] of common){
 const B=flip(A,0,1), S=29, T=mask(A.length)^mask(k);
 ck(E([calc(A).h,calc(B).h],[h,h+4]),"shared-cut pair full counts");
 for(const C of [A,B])ck(starts(C,S,x)===2&&starts(C,T,y)===2,"shared-cut two products");
 ck(entropy(B,38)===4&&entropy(A,38)===6,"same labeled transcript");
}
for(let S=1;S<1<<13;S++)if(pc(S)<=3&&common.every(([A])=>entropy(A,S)!==entropy(flip(A,0,1),S)))shared.push(S);
ck(E(shared,[38,98,134]),"smallest common cut list");
console.log("Common entropy probe {1,2,5} is minimal: PASS");

