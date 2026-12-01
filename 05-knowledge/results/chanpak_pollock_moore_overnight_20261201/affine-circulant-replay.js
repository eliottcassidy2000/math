
function cyclic(p,limit) {
let n=p+1, vars=Array(n).fill(-1), F=(1<<p)-1, rules=Array.from(vars,()=>[]), R=[];
for(let d=1;d<=n/2;d++){let ix=Array.from({length:n},(_,k)=>k).filter(k=>k&&k!==d);
for(let [i,k] of ix.entries())for(let j=i+1;j<ix.length;j++){let l=ix[j], c=Array(n).fill(0);c[k]++;c[(k-d+n)%n]--;c[l]--;c[(l-d+n)%n]++;
let x=c.map((v,j)=>[j,v]).filter(z=>z[1]);for(let [v] of x)rules[v].push(x); R.push(x);}}
const mod=x=>(x%p+p)%p, inv=x=>{for(let a=1;;a++)if(mod(x*a)===1)return a;};
const inverse=Array.from({length:p},(_,i)=>i?inv(i):0);
let nodes=0,best=0;
function solve(depth){if(++nodes>limit)return false;if(depth>best)best=depth;
let v=-1, m=F, len=p+1;
for(let w=1;w<n;w++)if(vars[w]<0){let mask=F;for(let e of rules[w]){let s=0, z=0, valid=true;for(let [j,a] of e){if(j===w)z=a;else if(vars[j]===-1){valid=false;break;}else s+=a*vars[j];}if(valid)mask&=~(1<<mod(-s*inverse[mod(z)]));}
let c=0;for(let y=mask;y;y&=y-1)c++;
if(!c)return false;if(c<len){len=c;v=w;m=mask;}}
if(v<0)return R.every(e=>mod(e.reduce((s,[j,a])=>s+vars[j]*a,0))!==0);
for(let y=m;y&&nodes<=limit;y&=y-1){vars[v]=31-Math.clz32(y&-y);if(solve(depth+1))return true;vars[v]=-1;}
return false;}
vars[1]=0;
for(let z=2;z<n;z++){vars[z]=1; if(solve(z))return {p,nodes,best,vars};vars[z]=0;if(nodes>limit)break;}
return {p,nodes,best};}

for(const [p,want,expected] of [[3,true,2],[5,true,4],[7,false,163],[13,false,270840]]){
 const r=cyclic(p,800000);
 if(Boolean(r.vars)!==want||r.nodes!==expected)throw Error(JSON.stringify(r));
 console.log(r);
}
