// Node.js, exact integer checks for order six and smaller.
function S(n, mask) {
  let k=0;
  const a=Array.from({length:n},()=>Array(n).fill(0));
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    a[i][j]=mask>>k++&1?-1:1; a[j][i]=-a[i][j];
  }
  return a;
}
function sq(a){
  return a.map(r=>r.map((_,j)=>r.reduce((z,x,k)=>z+x*a[k][j],0)));
}
function cut(a,bits) {
  const d=a.map((_,i)=>bits>>i&1?-1:1);
  return a.map((r,i)=>r.map((x,j)=>x*d[i]*d[j]));
}
function det(a) {
  if(!a.length) return 1;
  return a[0].reduce((z,x,j)=>z+x*(-1)**j*det(a.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
}
function pf(a){
  if(!a.length) return 1;
  let p=0;
  for(let j=1;j<a.length;j++)
    p+=(-1)**(j+1)*a[0][j]*pf(a.filter((_,i)=>i!==0&&i!==j)
                               .map(r=>r.filter((_,i)=>i!==0&&i!==j)));
  return p;
}
function polys(a) {
  const n=a.length, ans=Array(n+1).fill(0);
  for(let mask=0;mask<1<<n;mask++){
    const v=[...Array(n).keys()].filter(i=>mask>>i&1);
    ans[n-v.length]+=det(v.map(i=>v.map(j=>+(i===j||a[i][j]===1))));
  }
  return ans;
}
function triangles(a) {
  let c=0;
  for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)
    for(let k=j+1;k<a.length;k++) c+=+(a[i][j]===a[j][k]&&a[j][k]===a[k][i]);
  return c;
}
function H(a) {
  const n=a.length, dp=Array.from({length:1<<n},()=>Array(n).fill(0));
  for(let i=0;i<n;i++)dp[1<<i][i]=1;
  for(let m=1;m<1<<n;m++)for(let i=0;i<n;i++)if(dp[m][i])
    for(let j=0;j<n;j++)if(!(m>>j&1)&&a[i][j]===1)
      dp[m|1<<j][j]+=dp[m][i];
  return dp.at(-1).reduce((z,x)=>z+x,0);
}
function equal(a,b) { if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b})); }
const a=S(6,85), b=S(6,186);
equal(sq(a),sq(b)); equal([H(a),H(b)],[17,13]);
for(let i=0;i<64;i++)equal(polys(cut(a,i)),polys(cut(b,i)));
equal(polys(a),[4,14,24,24,15,6,1]);
for(let n=1;n<=5;n++)for(let mask=0;mask<1<<(n*(n-1)/2);mask++){
  const a=S(n,mask), c=triangles(a), a2=sq(a);
  const K=a.map(r=>[...r,1]); K.push([...a.map(()=>-1),0]);
  let p=0;
  for(let u=0;u<1<<(n+1);u++){
    const v=[...Array(n+1).keys()].filter(i=>u>>i&1);
    if(v.length%2===0)p+=pf(v.map(i=>v.map(j=>K[i][j])))**2;
  }
  const d=det(a.map((r,i)=>r.map((x,j)=>+(i===j||x===1))));
  equal(d*2**n,p); equal(d===1,c===0);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    const z=triangles(cut(a,(1<<i)|(1<<j)))-triangles(cut(a,1<<i))-triangles(cut(a,1<<j))+c;
    equal(z,a2[i][j]);
  }
}
console.log("All checks passed.");
