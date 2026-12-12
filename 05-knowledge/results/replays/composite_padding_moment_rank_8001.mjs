import assert from 'node:assert/strict';
const gcd=(a,b)=>b?gcd(b,a%b):a;
function divs(x){let d=[];for(let i=1;i*i<=x;i++)if(x%i===0){d.push(i);if(i*i!==x)d.push(x/i);}return d.sort((a,b)=>a-b);}
function basis(G){const dd=divs(G), group=new Map(), cols=dd.filter(x=>x>1).map(x=>[[x,1]]);
 for(let i=0;i<dd.length;i++)for(let j=i+1;j<dd.length;j++){const u=dd[i],v=dd[j],d=gcd(u,v);
  for(const k of new Set([...divs((v-u)/d),...divs((v+u)/d)]))if(k>=3&&k%2&&gcd(k,u*v)===1){
    const a=u%k;const key=k+":"+Math.min(a,k-a); const set=group.get(key)??new Set();set.add(k*G/u);set.add(k*G/v);group.set(key,set);
  }
 }
 for(const s of group.values()){const xs=[...s].sort((a,b)=>a-b);for(let i=1;i<xs.length;i++){const a=xs[0],b=xs[i],h=gcd(a,b);cols.push([[a,-b/h],[b,a/h]]);}}
 return cols;
}
function rank(G,P=1000003){
 const T=basis(G),D=T.length;
 const A=Array.from({length:D},()=>new Float64Array(D));
 for(let c=0;c<D;c++)for(const [d,b] of T[c]){let w=1;for(let j=0;j<D;j++){A[j][c]=(A[j][c]+(b%P)*w)%P;w=w*(d%P)%P;}}
 const pow=(x,e)=>{let b=1;while(e){if(e%2)b=b*x%P;x=x*x%P;e=Math.floor(e/2);}return b;};
 let r=0;
 for(let c=0;c<D;c++){let i=r;while(i<D&&!A[i][c])i++;if(i===D)continue;[A[r],A[i]]=[A[i],A[r]];const z=pow((A[r][c]+P)%P,P-2);
 for(let i=r+1;i<D;i++)if(A[i][c]){const a=(A[i][c]+P)*z%P;for(let j=c;j<D;j++)A[i][j]=(A[i][j]-a*A[r][j])%P;}
 r++;}
 return {G,D,r};
}
const P=1000003;
for(let a=2;a*a<=P;a++)assert.notEqual(P%a,0);
let checked=0, max={D:0};
for(let G=3;G<=8001;G+=2){const a=rank(G,P);assert.equal(a.r,a.D,"rank at "+G);if(a.D>max.D)max=a;checked++;}
assert.deepEqual(max,{G:7245,D:276,r:276});
console.log({checked,P,max});
