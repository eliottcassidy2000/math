
const pc=x=>{let n=0;while(x){n++;x&=x-1;}return n;};
function trim(x){while(x&&!(x&1))x>>=1;return x;}
function divD(x){let y=0;for(let i=31-Math.clz32(x);i>=1;i--)if(x&(1<<i)){x^=(1<<i)|(1<<(i-1));y|=1<<(i-1);}if(x)throw Error("not divisible");return y;}
function rails(n){let a=0,b=0;for(let i=0;i<=30&&n>>i;i++)if(n&(1<<i)){if(i%2)a0();else a|=1<<(i/2);function a0(){b|=1<<((i-1)/2);}}return [a,b];}
function normal(x){x=trim(x);while(x&&pc(x)%2===0)x=divD(x);while(x>1){const [f,g]=rails(x);if(g)break;x=f;}return x;}
const memo=new Map([[0,[0,1]],[1,[1,1]]]);function W(x){x=normal(x);if(memo.has(x))return memo.get(x);const [f,g]=rails(x),r=[f,g,f^g,f^(g<<1)].map(W);const D=Math.max(...r.map(z=>z[1]));let a=r.reduce((s,[n,d])=>s+n*(D/d),0),b=3*D;while(a&&a%3===0&&b%3===0){a/=3;b/=3;}const y=[a,b];memo.set(x,y);return y;}
function rev(x){let y=0;while(x){y=(y<<1)|(x&1);x>>=1;}return y;}
function family(x){x=normal(x);if(x<=1)return true;const ys=[x,rev(x)];for(let j=1;j<=25;j++)for(const y of ys){const P=2**j;if(y===2**(P-1)-1||y===2**(P+1)-1||y===3+2**P||y===3+2**(P+1))return true;if(P>31)break;}return false;}
function check(bits){let keys={},n=0,cut=[],small=null;for(let x=1;x<(1<<bits);x+=2){const [a,b]=W(x);const y=normal(x);if((9*a<14*b)!==family(x))throw [x,y,a,b,family(x)];if(9*a===14*b&&cut.length<8)cut.push(y);if(9*a>=14*b&&(!small||a*small[1]<b*small[0]))small=[a,b,y];if(9*a<14*b)keys[a+"/"+b]=(keys[a+"/"+b]??0)+1;n++;}return {n,keys,cut,small};}

const assert=require("node:assert/strict");const r=check(17);assert.equal(r.n,65536);assert.deepEqual(r.cut,[]);assert.deepEqual(r.small,[43,27,37]);assert.deepEqual(W(37),[43,27]);console.log(r);
