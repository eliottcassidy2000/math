const A=(x)=>{if(!x)throw Error("assertion")};
const C=n=>n*(n-1)/2;
const seq=n=>Array.from({length:n},(_,i)=>i);
function pairs(n) { return seq(n).flatMap(i=>seq(i).map(j=>[j,i])); }
function rank(rows,p) {
  let a=rows.map(r=>r.map(x=>(x%p+p)%p)), k=0;
  for(let j=0;j<a[0].length && k<a.length;j++){
    let q=a.findIndex((r,i)=>i>=k&&r[j]!==0);
    if(q<0)continue;
    [a[q],a[k]]=[a[k],a[q]];
    const inv=seq(p).find(x=>(x*a[k][j])%p===1);
    for(let i=k+1;i<a.length;i++) if(a[i][j]){
      const t=a[i][j]*inv%p;
      for(let h=j;h<a[i].length;h++)a[i][h]=(a[i][h]-t*a[k][h]+p*p)%p;
    }
    k++;
  }
  return k;
}
const dis=(e,f)=>e.every(x=>!f.includes(x));
function lap(n) {
  const E=pairs(n); return E.map((e,i)=>E.map((f,j)=>i===j?C(n-2):dis(e,f)?-1:0));
}
const out=[];
for(const p of [5,7,11,13,17,19]){
  const n=p+1,E=pairs(n),L=lap(n),small=lap(p),m=E.length,d=m-n-1;
  A(rank(L,p)===n && rank(small,p)===C(p)-p+1);
  const B=seq(n).map(i=>E.map(e=>+e.includes(i)));
  const checks=[];
  let R=[];
  for(let k=1;k<=n;k++){
    const i=k-1,V=seq(n).filter(j=>j!==i),v=V.pop();
    R.push(...V.map(j=>E.map(e=>+(e.includes(i)&&e.includes(j))-(e.includes(i)&&e.includes(v)))));
    const r=n-k;
    const got=rank([...B,...R],p)-n;
    A(got===d-(r>=3?C(r)-r:0));
    checks.push(got);
  }
  out.push([p,d,checks]);
}
emit(out);

function emit(x) { console.log(JSON.stringify(x)); }
