
const pp=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)pp.push([i,j]);
const raw=Array(7).fill(0);
pp.forEach(([i,j],k)=>{if(70818>>k&1)raw[j]|=1<<i;else raw[i]|=1<<j});
const bits=(r,i,j)=>r[i]>>j&1, def=3+(1<<6)+(1<<7);
function bit(a,i,j){if(i<6&&j<6)return bits(raw,i,j);if(i<6)return j>6;if(j<6)return i===6;return i<j}

function polynomials(mark){
  const B=mark?[[0,1],[2,3],[4,5],[6],[7],[8]]:[[0],[1],[2],[3],[4,5],[6],[7],[8]];
  const n=B.length,out=new Map(), K=1<<n;
  for(let s=0;s<512;s++){
    if(mark&&B.some(b=>b.length===2&&((s>>b[0]^s>>b[1])&1)))continue;
    let e=0,d=0;
    for(let i=0;i<9;i++)if((s^def)>>i&1){if(i===6||i===7)d++;else e++;}
    const W=B.map((X,i)=>B.map((Y,j)=>{
      const p=[0,0,0];if(i!==j)for(let x of X)for(let y of Y)
      p[+(x===6||x===7)+ +(y===6||y===7)]+=bit(0,x,y)^(s>>x&1)^(s>>y&1);
      return [p[1]+16*p[2],p[0]];
    }));
    const T=Array.from({length:K},()=>new Int16Array(32).fill(1000));T[0][0]=0;
    for(let S=1;S<K;S++)for(let i=0;i<n;i++)if(S>>i&1){
      let R=S^(1<<i), k=0,c=0; for(let j=0;j<n;j++)if(R>>j&1){k+=W[i][j][0];c+=W[i][j][1]}
      for(let j=0;j+k<32;j++)if(T[R][j]+c<T[S][j+k])T[S][j+k]=T[R][j]+c;
    }
    for(let k=0;k<32;k++){const C=T[K-1][k];if(C===1000)continue;
      const A=k>>4,B=k&15,key=[A,B,d,e].join(',');const q=out.get(key);
      if(!q||C<q[2])out.set(key,[A,B,C,d,e]);
    }
  }
  return [...out.values()];
}
function cert(mark){
 let P=polynomials(mark);
 const tests=mark?[[0,0,0,4],[1,0,4,4]]:[[0,0,0,3],[1,0,4,3],[1,0.5,4,4]];
 for(let [l,m,r,t] of tests)for(let [A,B,C,d,e] of P){
   let q=A+l*d, b=B+l*e+m*d-r, c=C+m*e-t;
   if (q<0||q*25+b*5+c<0||q*10+b<0)throw Error(JSON.stringify([l,m,r,t,q,b,c]));
 }
 const want=mark?[[0,4,4,0,0],[0,0,4,0,4]]:[[0,4,4,0,0],[0,2,3,0,2],[0,0,3,0,4]];
 for(let q of want)if(!P.some(p=>String(p)===String(q)))throw Error('missing '+q);
 const mn=(a,pin)=>Math.min(...P.filter(([A,B,C,d,e])=>!pin||d+e===0).map(([A,B,C,d,e])=>A*a*a+B*a+C+d*a+e));
 const anchor=a=>mn(a,true);
 for(let a=1;a<=14;a++)if(anchor(a)!==4*a+4||mn(a,false)!==Math.min(a+4,mark?8:7))throw Error('bad a '+a);
 return P.length;
}

function witness(s,order){
  const w=[1,1,1,1,1,1,2,2,1];
  let nb=0;for(let i=0;i<order.length;i++)for(let j=0;j<i;j++)
  for(let x of order[i])for(let y of order[j])nb+=(bit(0,x,y)^(s>>x&1)^(s>>y&1))*w[x]*w[y];
  return nb;
}
const checks=[
 [def,[[4,5],[2,3],[8],[6],[0,1],[7]],12],
 [def^60,[[8],[6],[2],[0],[3],[1],[4,5],[7]],3],
 [def^60,[[8],[6],[0,1],[4,5],[2,3],[7]],4],
 [def^(1<<7),[[4,5],[2,3],[7],[8],[6],[0,1]],4]
];
for(let [s,order,v] of checks)if(witness(s,order)!==v)throw Error('incorrect physical witness');
console.log('Exact coefficient entries:',cert(false),cert(true));
