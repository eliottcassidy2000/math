// Replay: node 04-computation/experiments/collatz_nonsquare_two_involutions_20261210.js
// Checks integer endpoint divisibility; the affine identity proves it in general.
console.log(JSON.stringify((()=>{
const g=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};
function end(w){let p=1n,q=1n,c=0n;for(let v of w){const d=2n**BigInt(v);c=p+d*c;p*=3n;q*=d}return[p,q,c]}
let checked=0;for(let [U,V] of [[[1],[2]],[[1,2],[3]],[[2,4],[1,3,1]]]){
let [pu,qu]=end(U),[pv,qv]=end(V);
for(let odd of [false,true])for(let k=0;k<=5;k++)for(let i=1;i<=24;i++){
let a=11+k+i,b=13+k+i,c=1+i%7,d=7+k+i%5;
let as=Array.from({length:k},(_,j)=>1+(j+i)%2),bs=Array.from({length:k},(_,j)=>1+(j+i)%2);
let h=bs.reduce((a,b)=>a+b,0);if(h>=d)continue;
let G=as.flatMap((x,j)=>[x,bs[j]]).concat(a-as.reduce((a,b)=>a+b,0));
let n=[...G,b-h,...G,d-h,...(odd?[c,b,a,b,a-c,b-d]:[a,b,a,2*b-d])];
if(!odd && n.slice(0,n.length/2).join()===n.slice(n.length/2).join())throw Error("square");
let [p,q,t]=end(n.flatMap((x,j)=>Array.from({length:x},()=>j%2?V:U).flat()));
let M=pu**BigInt(a)*pv**BigInt(b)+qu**BigInt(a)*qv**BigInt(b);
if((p-q)%M||t%M||g(p-q,t)%M)throw Error(JSON.stringify({k,i,odd}));
checked++;
}} if(checked!==864)throw Error('incorrect number of controls'); return {checked};
})()));
