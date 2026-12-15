// Run with Node. Verify both +100 witnesses and rule out smaller opposite-corner boards.
const cases = [[0,0],[1,0],[0,1],[1,1]];
function profile(n,mask){
  const adj = new Uint32Array(n), dp = new Uint32Array(n << n);
  return cases.map(([u,v])=>{
    adj.fill(0); dp.fill(0); let k=0;
    for(let i=0;i<n;i++) for(let j=i+1;j<n;j++){
      const back=j<4? (i===0 && j===2 && u)||(i===1 && j===3 && v): ((mask>>k++)&1);
      if(back)adj[j]|=1<<i; else adj[i]|=1<<j;
    }
    for(let i=0;i<n;i++) dp[(1<<i)*n+i]=1;
    const full=(1<<n)-1;
    for(let s=1;s<full;s++)for(let t=s;t;t&=t-1){
      const i=31-Math.clz32(t&-t), z=dp[s*n+i];
      if(z)for(let q=adj[i]&~s;q;q&=q-1){
        const b=q&-q; dp[(s|b)*n+31-Math.clz32(b)]+=z;
      }
    }
    return dp.slice(full*n).reduce((a,b)=>a+b,0);
  });
}
for(const [m,expect] of [[4045808,'19,123,23,119'],[1992258,'63,103,109,163']])
  if(profile(8,m).join(',')!==expect) throw Error('eight-vertex witness');
for(let n=4;n<8;n++)for(let mask=0;mask<1<<(n*(n-1)/2-6);mask++){
  const h=profile(n,mask);
  for(const i of [0,1]){
    const lo=Math.min(h[i],h[3-i]), hi=Math.max(h[i],h[3-i]);
    if(hi-lo===100&&(lo===19||lo===63))throw Error('smaller witness '+[n,mask,h]);
  }
}
console.log('Both witnesses verified; order eight is minimal with this marked four-class chart.');
