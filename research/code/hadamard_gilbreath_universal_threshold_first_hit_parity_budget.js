
const N=216,B=[[1n]];for(let n=1;n<=N;n++)B.push(Array.from({length:n+1},(_,k)=>(B[n-1][k]??0n)+(B[n-1][k-1]??0n)));
function bin(n,k){return B[n][k]??0n}
function v2(x){if(x===0n)return Infinity;let i=0;while(!(x&1n)){i++;x>>=1n}return i}
function first(n,t){if(t<1||t>n)return {g:0,lb:0};let vals=[],c=0n;for(let k=t;k<=n;k++)c+=bin(n,k);vals.push(v2(c));for(let j=1;j<=n;j++){let s=0n;for(let a=Math.max(0,t-1-(n-j));a<=Math.min(t-1,j-1);a++){let v=bin(j-1,a)*bin(n-j,t-1-a);s+=a%2?-v:v}vals.push(v2(s))}let v=Math.min(...vals),A=vals.map(x=>x===v),g=n-v;let ones=A.every((x,i)=>x===A[n-i]);let even=A.every((x,i)=>i<2||A[i-2]===x);return {g,lb:g+(!ones&&!even?1:0),ones,even}}

{const memo=new Map;
function equalcost(w,t){let S=w.reduce((a,b)=>a+b,0);if(t<=0||t>S)return 0;t=Math.min(t,S+1-t);w=w.sort((a,b)=>a-b);let key=w.join(',')+'|'+t;let z=memo.get(key);if(z!==undefined)return z;
let i=w.findIndex((x,i)=>i&&w[i-1]===x);let rem,ans;if(i!==-1){let a=w[i];rem=w.filter((_,j)=>j!==i&&j!==i-1);ans=1+Math.max(equalcost(rem.concat(2*a),t),equalcost(rem,t-a))}else{let a=w.at(-1);rem=w.slice(0,-1);ans=1+Math.max(equalcost(rem,t),equalcost(rem,t-a))}
memo.set(key,ans);return ans}
for(let [n,t] of [[135,59],[152,67],[163,71],[216,107]])console.log("threshold",n,t,first(n,t),equalcost(Array(n).fill(1),t));}
{const memo=new Map;
function equalcost(w,t){let S=w.reduce((a,b)=>a+b,0);if(t<0||t>S)return 0;if(!w.length)return 0;t=Math.min(t,S-t);w=w.sort((a,b)=>a-b);let key=w.join(',')+'|'+t;let z=memo.get(key);if(z!==undefined)return z;
let i=w.findIndex((x,i)=>i&&w[i-1]===x);let rem,ans;if(i!==-1){let a=w[i];rem=w.filter((_,j)=>j!==i&&j!==i-1);ans=1+Math.max(equalcost(rem.concat(2*a),t),equalcost(rem,t-a))}else{let a=w.at(-1);rem=w.slice(0,-1);ans=1+Math.max(equalcost(rem,t),equalcost(rem,t-a))}
memo.set(key,ans);return ans}
function eqfour(n,t){let vals=[];for(let j=0;j<=n;j++){let x=0n;for(let a=Math.max(0,t-(n-j));a<=Math.min(j,t);a++)x+=(a%2?-1n:1n)*bin(j,a)*bin(n-j,t-a);vals.push(v2(x))}return vals}
for(let[n,t]of[[135,59],[152,67],[163,71],[216,107]]){let a=eqfour(n-1,t-1),v=Math.min(...a);console.log({n,t,exactGran:n-v,upper:1+equalcost(Array(n-1).fill(1),t-1),minWeights:a.map((x,i)=>v===x?i:null).filter(x=>x!==null).slice(0,25)})}
}
