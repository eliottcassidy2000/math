// node replay.js
// Exact small checks. The theorem is asymptotic; this file makes no finite
// optimality assumption about the two-half board.
function extrema(n){
 const N=1<<n;
 const rows=[];
 for(let code=0;code<3**n;code++){
  let w=code;const lo=[-1,-1,-1],hi=[-1,-1,-1];
  for(let j=0;j<n;j++){const s=w%3;w=Math.floor(w/3);if(lo[s]===-1)lo[s]=j;hi[s]=j;}
  rows.push([hi[0],lo[1],hi[1],lo[2]]);
 }
 function reads(A,B,edge){
  let h=0;
  for(const [l,a,b,r] of rows){
   if(l>=0&&(A>>l&1))continue;
   if(r>=0&&!(B>>r&1))continue;
   if(a===-1){if(edge)h++;}
   else if((A>>a&1)&&!(B>>b&1))h++;
  }
  return h;
 }
 const H=(a,b)=>reads(a,b,true)+reads(b,a,false);
 let max=0,pair;
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){const h=H(a,b);if(h>max){max=h;pair=[a,b];}}
 const tape=(1<<Math.floor(n/2))-1;
 return {n,max,balanced:H(tape,tape),pair,ceiling:2*3**n};
}
const expected=[[3,1],[5,5],[15,11],[45,45],[151,137],[509,509],[1743,1685]];
for(let n=1;n<=7;n++){
 const result=extrema(n);
 if(result.max!==expected[n-1][0]||result.balanced!==expected[n-1][1])throw Error(JSON.stringify(result));
 console.log(JSON.stringify(result));
}
