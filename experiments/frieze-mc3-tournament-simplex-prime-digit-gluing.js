const assert=require('node:assert/strict');
const range=n=>Array.from({length:n},(_,i)=>i);
const choose=(a,k)=>k===0?[[]]:a.flatMap((v,i)=>choose(a.slice(i+1),k-1).map(t=>[v,...t]));
const mod=(x,n)=>(x%n+n)%n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pf=(A,[a,b,c,d])=>A[a][b]*A[c][d]-A[a][c]*A[b][d]+A[a][d]*A[b][c];
let cases=0, candidates=0;
for (let N=2;N<=18;N++) for(let g=1;g<N;g++) if(N%g===0){
  const M=N/g,h=gcd(g,M),m=M/h,n=5,S=range(n); 
  for(const u of range(M)) if(gcd(u,M)===1) for(let trial=0;trial<7;trial++){
    let inv=range(M).find(v=>mod(u*v,M)===1);
    const rows=[0,1].map(r=>S.map(i=>mod((i+1)*(i+trial+3+r*r)+trial*(r+2)*i*i,M)));
    const T=choose(S,4), E=choose(S.slice(2),2), canon=E.map(([i,j])=>mod(inv*(rows[0][i]*rows[1][j]-rows[0][j]*rows[1][i]),M));
    const A=S.map(()=>S.map(()=>0));
    function set(i,j,v){A[i][j]=g*v;A[j][i]=-g*v;}
    set(0,1,u);for(let i=2;i<n;i++){set(0,i,rows[0][i]);set(1,i,rows[1][i]);}
    let count=0;
    for(const x of range(M))for(const y of range(M))for(const z of range(M)){
      const V=[x,y,z];E.forEach(([i,j],k)=>set(i,j,V[k]));
      const raw=T.every(t=>mod(pf(A,t),N)===0);
      const normalized=T.every(t=>mod(pf(A,t)/g**2,M)===0);
      assert.equal(raw,V.every((v,k)=>mod(v-canon[k],m)===0));
      assert.equal(normalized,V.every((v,k)=>v===canon[k]));
      count+=raw;candidates++;
    }
    assert.equal(count,h**E.length);cases++;
  }
}
let faces=0;
for(const q of [3,7,11,19,23,31]){
  const S=range(q+1), sq=new Set(range(q-1).map(x=>mod((x+1)**2,q)));
  const chi=x=>sq.has(mod(x,q))?1:-1;
  const A=S.map(i=>S.map(j=>i===j?0:i===q?1:j===q?-1:chi(j-i)));
  const diamond=t=>Math.abs(pf(A,t))===3;
  for(const t of choose(S,3)){
    assert.equal(S.filter(v=>!t.includes(v)&&diamond([...t,v])).length,(q+1)/4);
    faces++;
  }
  const b=S.filter(x=>![q,0,1].includes(x)&&diamond([q,0,1,x]));
  assert.equal(b.length,(q+1)/4);
  if(q===7)assert.deepEqual(b,[3,5]);
}
console.log({cases,candidates,faces});
