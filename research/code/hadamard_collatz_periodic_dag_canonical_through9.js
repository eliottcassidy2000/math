
function census(t){let T=[[0,1],[0,1]],o=[0,1],dep=[0,0],ids=[-2,-1],bl=[-1,-1],bv=[0,0],sig=new Set(["0:0:1","1:0:1"]),count=0,positive=new Set,examples={};
function out(n){let a=T.length-1;for(let k=30-Math.clz32(n);k>=0;k--)a=T[a][n>>k&1];return o[a]}
function accept(){count++;if(count%1000000===0)console.log({t,count,positive:positive.size});let root=T.length-1,last=bl[root]>=0?(1<<bl[root])+bv[root]:o[root]!==1?1:0;
let start=last+1;for(let phase=0;phase<2;phase++){let x=((start&1)^phase)?1:2,big=false,ok=true;
for(let n=start-1;n>=1;n--){let b=out(n)^phase;if(!big){if(b){let u=2*x-1;if(u%3){ok=false;break}x=u/3}else x*=2;if(x>2**50){x=BigInt(x);big=true}}else{if(b){let u=2n*x-1n;if(u%3n){ok=false;break}x=u/3n}else x*=2n}}
if(!ok)continue;if(!big)x=BigInt(x);for(let b0=0;b0<2;b0++){let y=b0?((2n*x-1n)%3n===0n?(2n*x-1n)/3n:0n):2n*x;if(y>0n){let k=String(y);positive.add(k);if(!examples[k])examples[k]={T:T.map(r=>r.slice()),o:o.slice(),phase,b0,start};}}
}}
function rec(roots=0){let k=T.length;if(k===t+2){if(roots===(1<<(k-1)))accept();return}let pop=0,v=roots;while(v){v&=v-1;pop++}if(pop>t+3-k)return;
for(let a=0;a<k;a++)for(let b=0;b<k;b++)for(let y=0;y<2;y++){let h=1+Math.max(dep[a],dep[b]),ix=(y*64+a)*64+b;if(h<dep[k-1]||(h===dep[k-1]&&ix<=ids[k-1]))continue;let key=y+":"+a+":"+b;if(sig.has(key))continue;
let L=-1,V=0;for(let [z,j] of [[0,a],[1,b]]){if(o[j]!==z&&(L<1||(L===1&&z>V))){L=1;V=z}if(bl[j]>=0){let l=bl[j]+1,v=(z<<bl[j])+bv[j];if(l>L||(l===L&&v>V)){L=l;V=v}}}
sig.add(key);T.push([a,b]);o.push(y);dep.push(h);ids.push(ix);bl.push(L);bv.push(V);rec((roots&~((1<<a)|(1<<b)))|(1<<k));bv.pop();bl.pop();ids.pop();dep.pop();o.pop();T.pop();sig.delete(key)}
}
rec();return {t,m:t+3,count,positive:[...positive],examples};}
function cycleBound(m){let R=2**(m-1),max=0,binding=[];for(let r=1;r<=R;r++){let B=1n<<BigInt(r),o=0,p=1n;while(p*3n<B){p*=3n;o++}if(!o)continue;let fail=x=>(3n*BigInt(x)+1n)**BigInt(o)<B*BigInt(x)**BigInt(o),l=1,h=1;while(!fail(h))h*=2;while(l<h){let a=Math.floor((l+h)/2);if(fail(a))h=a;else l=a+1}if(l>max){max=l;binding=[r,o]}}
// All smaller cycle minima must reach 1 by direct exact iteration; memoize along already checked paths.
let done=new Set([1n,2n]),maxSteps=0;for(let x=1;x<max;x++){let n=BigInt(x),a=[],local=new Set;while(!done.has(n)){if(local.has(n))throw Error("cycle discovered");local.add(n);a.push(n);n=n&1n?(3n*n+1n)/2n:n/2n;}maxSteps=Math.max(maxSteps,a.length);for(let v of a)done.add(v)}return{m,R,max,binding,maxSteps}}
let U=new Set(["1","2","4","8"]);for(let t=1;t<=6;t++){let a=census(t);for(let x of a.positive)U.add(x);console.log({t,m:a.m,count:a.count,positive:a.positive.length,union:U.size,max:[...U].map(BigInt).reduce((a,b)=>a>b?a:b).toString(),cycle:cycleBound(t+3)});if(U.size!==({1:9,2:29,3:88,4:213,5:701,6:1994})[t])throw Error("census");if(t===6)console.log({newPositive:a.positive.sort((a,b)=>BigInt(a)<BigInt(b)?-1:1)})}
