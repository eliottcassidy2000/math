// Run with Node: exact topology/color census and marked seam checks.
const census=[];
for(let n=3;n<=7;n++){
  const E=[];
  for(let i=0;i<n;i++) for(let j=i+2;j<n;j++) E.push([i,j]);
  const N=1<<E.length, full=N-1;
  const R=E.map(([i,j])=>E.findIndex(([u,v])=>u===n-1-j&&v===n-1-i));
  function cuts(s){
    let c=0;
    for(let i=0;i<n-1;i++) if(!E.some(([u,v],k)=>u<=i&&i<v&&(s>>k&1))) c|=1<<i;
    return c;
  }
  const count=[0,0,0,0];
  for(let m=0;m<N;m++){
    const other=m^full;
    if(m>=other) continue;
    const reflected=R.reduce((a,k,i)=>a|((m>>k&1)<<i),0);
    const [l,r]=[cuts(m),cuts(other)];
    if(l&&r) throw Error('Two nonstrong ends');
    count[(m===reflected?0:2)+(l||r?0:1)]++;
  }
  census.push([n,...count]);
}
let tests=0;
for(let n=3;n<=5;n++){
  const E=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
  const N=1<<E.length, V=(1<<n)-1;
  for(let m=0;m<N;m++){
    const A=Array.from({length:n},()=>Array(n).fill(0));
    for(let k=0;k<E.length;k++){const [i,j]=E[k]; A[i][j]=m>>k&1;A[j][i]=1-A[i][j];}
    const R=A.map(row=>row.slice());
    for(let i=0;i<n;i++)R[i][i]=1;
    for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++) R[i][j]|=R[i][k]&R[k][j];
    function H(S){
      function pref(i,W){
        if(!W) return 1;
        let a=0;
        for(let j=0;j<n;j++)if((W>>j&1)&&A[i][j]) a+=pref(j,W^(1<<j));
        return a;
      }
      let a=S===0?1:0;
      for(let j=0;j<n;j++)if(S>>j&1)a+=pref(j,S^(1<<j));
      return a;
    }
    const before=H(V);
    for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u][v]&&!R[v][u]){
      function seam(i,S,odd){
        if(i===v) return odd?H(V^S):0;
        let t=0;
        for(let j=0;j<n;j++)if(!(S>>j&1)&&A[i][j])t+=seam(j,S|(1<<j),!odd);
        return t;
      }
      const expected=2*seam(u,1<<u,true);
      A[u][v]=0; A[v][u]=1;
      const actual=H(V)-before;
      A[u][v]=1; A[v][u]=0;
      if(expected!==actual)throw Error('Wrong seam increment');
      tests++;
    }
  }
}
console.log({census,tests});
