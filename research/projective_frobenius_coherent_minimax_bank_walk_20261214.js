// Test all complete weight banks of at most 6 named orbits (weights 1..5).
function verify(w){
 const n=w.length,N=1<<n,S=w.reduce((a,b)=>a+b,0),sums=new Array(N).fill(0),layers=Array.from({length:S+1},()=>[]);
 const pref=[0];for(const a of w)pref.push(pref.at(-1)+a);
 for(let m=0;m<N;m++){for(let i=0;i<n;i++)if(m>>i&1)sums[m]+=w[i];layers[sums[m]].push(m);}
 function bank(k){let mask=0;for(let i=n-1;i>=0;i--)if(k>pref[i]){mask|=1<<i;k-=w[i];}if(k)throw Error("residual");return mask;}
 let M=0;
 for(let k=1;k<=S;k++){
  if(sums[bank(k)]!==k)throw Error("weight");
  M=Math.max(M,sums[bank(k)^bank(k-1)]);
  const L=w[pref.findIndex(x=>x>=k)-1];if(M!==2*L-1)throw Error("wrong prefix cost");
 }
 const dp=new Array(N).fill(Infinity);dp[0]=0;
 for(let k=1;k<=S;k++)for(const m of layers[k]){
   for(const p of layers[k-1])dp[m]=Math.min(dp[m],Math.max(dp[p],sums[m^p]));
 }
 for(let k=1;k<=S;k++){
  const L=w[pref.findIndex(x=>x>=k)-1];
  if(Math.min(...layers[k].map(m=>dp[m]))!==2*L-1)throw Error("not optimal");
 }
}
let checked=0;
function recur(w,s){if(w.length){verify(w);checked++;}if(w.length===6)return;for(let L=w.at(-1)||1;L<=Math.min(s+1,5);L++)recur([...w,L],s+L);}
recur([],0);console.log(checked+" stocks checked by brute-force minimax.");
