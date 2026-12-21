# The hybrid suffix ledger certifies 2,838 anchored appends

On the actual prime prefix through 80,420,113, this certifies **2,838 arbitrary positive terminal half-gaps at most 8,192**, permanently binary from depth **4,690,764**, giving **1,755** rows of margin. The original prime-2 wall needs zero appended parity reads. This uses the [suffix formula](./gauss-gilbreath-suffix-charge-overlapping-height-ledger.md), not the invalid local replay or an infinite Gilbreath claim.

Fix 127 quotas of 64 and a final 63. Perform the first 128−k drops using Neményi's [packed opposite-half decoder](./nemenyi-gilbreath-2780-uneven-terminal-height-quotas.md) and ordinary restart. Continue from that certified cap at that column. In the last k drops, use one charge suffix per predecessor release, clamping release times from below to the column's new starting time. Each suffix is scanned forward once, serving all later cap targets as the guaranteed charge rises. The target completion is the maximum over its suffix deadlines.

| Final suffix layers | Verified width | Depth at that width | Depth at 2,780 |
|---:|---:|---:|---:|
| 0 | 2,780 | 4,690,137 | 4,690,137 |
| 4 | 2,783 | 4,690,754 | 4,681,840 |
| 8 | 2,787 | 4,691,613 | 4,670,750 |
| 16 | 2,794 | 4,690,325 | 4,648,818 |
| 32 | 2,809 | 4,690,671 | 4,604,659 |
| 64 | **2,838** | **4,690,764** | **4,516,512** |

Use the original C++ through `run`, excluding its `main`, and append the following. Run with arguments `4 8 16 32 64`. The charge oracle pairs opposite halves and uses the actual packed tape.

```cpp
vector<int> suffix_run(vector<W> tape,const vector<int>& Q,int cut){
 const int L=Q.size();
 vector<int> P(L+1,0),prev(L,16),out;
 for(int i=0;i<L;i++)P[i+1]=P[i]+Q[i];
 assert(P.back()==8191);
 for(int j=0;j<4096;j++){
  Work w(j);vector<int> next(L,16);
  int t0=16;
  for(int a=0;a<cut;a++){t0=w.finish(tape,j,max(t0,prev[a]),Q[a],N); if(t0>N)return out; next[a]=t0;}
  for(int a=L-1;a>=cut;a--){
    int t=max(prev[a],t0),l=a;
    if(j==0){
      int z=0;
      while(l<L&&t<N){
       z+=(tape[t>>6]>>(t&63))&1;t++;
       while(l<L&&z>=P[l+1]-P[a]){next[l]=max(next[l],t);l++;}
      }
    }else{
      for(auto &z:w.L){fill(z.a.begin(),z.a.end(),0);fill(z.b.begin(),z.b.end(),0);}
      auto &bottom=w.L.front();const auto &top=w.L.back();
      while(l<L&&t<N){
       const int r=t&(w.R-1),bit=(tape[t>>6]>>(t&63))&1;t++;
       if(bit)bottom.a[r]++;else bottom.b[r]++;
       for(size_t k=0;k+1<w.L.size();k++){
         auto &z=w.L[k],&u=w.L[k+1];const int p=r&(z.half-1),q=p+z.half;
         int na=z.a[p]+z.a[q],nb=z.b[p]+z.b[q];
         if(z.free){na=min(na,nb);nb=min(z.a[p]+z.b[q],z.b[p]+z.a[q]);}
         if(na==u.a[p]&&nb==u.b[p])break;u.a[p]=na;u.b[p]=nb;
       }
       int z=w.f?min(top.a[0],top.b[0]):top.a[0];
       while(l<L&&z>=P[l+1]-P[a]){next[l]=max(next[l],t);l++;}
      }
    }
    if(l<L)return out;
  }
  swap(prev,next);out.push_back(prev.back());nextlane(tape,N);
 }
 return out;
}
int main(int argc,char**argv){auto v=source();for(int i=1;i<argc;i++){int k=atoi(argv[i]);vector<int> Q(128,64);Q.back()--;auto z=suffix_run(v,Q,128-k);cout<<k<<" "<<z.size()<<" "<<z.back()<<" "<<z[2779]<<endl;}}
```
