// Four active Fano frequencies. See FANO.md for the reductions.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;

constexpr int p=71, d=72, sizeH=2968;
int mod(int a) { return (a%p+p)%p; }
int read() { int x; int r=scanf("%d",&x); assert(r==1); return x; }
int inv[p], rt[p], sq[d], quad[d];
unsigned short roots[p][p][p];
int basis[224][14], pairs[3][2][sizeH][2];
int val[7][d][224];
struct Triple {
    int v[3];
    int& operator[](int i){return v[i];}
};
Triple single[7][d], duo[7][7][d][d];
vector<int> squares;
int dir(int s,int k) { return k ? (s==71?1:s) : int(s!=71); }

void init(){
    for(int i=1;i<p;i++) {
        for(int j=1;j<p;j++) if(i*j%p==1) inv[i]=j;
        if(i<=35){rt[i*i%p]=i; squares.push_back(i*i%p);}
    }
    squares.push_back(0);
    for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++){
        unsigned short x=0;
        if(a==0 && b==0 && c==0) x=65535;
        else for(int w=0;w<p;w++) if((a*w*w+b*w+c)%p==0)
            x=(x<<8)+(w+1);
        roots[a][b][c]=x;
    }
    for(int i=0;i<d;i++){
        int a=dir(i,0),b=dir(i,1);
        quad[i]=(12*a*a+94*a*b+50*b*b)%p;
        assert(quad[i]);
    }
    for(auto &row:basis)for(auto &x:row)x=read();
    for(auto &s:pairs)for(auto &u:s)for(auto &row:u)for(auto &x:row)x=read();
    for(int i=0;i<7;i++)for(int s=0;s<d;s++)for(int u=0;u<224;u++)
        val[i][s][u]=(dir(s,0)*basis[u][2*i]+dir(s,1)*basis[u][2*i+1])%p;

    // For each projected pair form L the coefficients of L^2 at one mode.
    for(int l=0;l<3;l++){
        int64_t coeff[7][7][3][3]={};
        for(int sign=0;sign<2;sign++)for(auto &uv:pairs[l][sign]){
            int C[7][3];
            for(int i=0;i<7;i++){
                int x=(basis[uv[0]][2*i]+basis[uv[1]][2*i])%p;
                int y=(basis[uv[0]][2*i+1]+basis[uv[1]][2*i+1])%p;
                C[i][0]=x*x%p; C[i][1]=2*x*y%p; C[i][2]=y*y%p;
            }
            for(int i=0;i<7;i++)for(int j=i;j<7;j++)
                for(int a=0;a<3;a++)for(int b=0;b<3;b++)
                    coeff[i][j][a][b]+=(sign?-1:1)*C[i][a]*C[j][b];
        }
        int mono[d][3];
        for(int s=0;s<d;s++){
            int x=dir(s,0),y=dir(s,1);
            mono[s][0]=x; mono[s][1]=x*y; mono[s][2]=y*y%p;
        }
        for(int i=0;i<7;i++)for(int j=i;j<7;j++)for(int a=0;a<d;a++)
            for(int b=0;b<d;b++){
                int t=0;
                for(int r=0;r<3;r++)for(int s=0;s<3;s++)
                    t+=mod(int(coeff[i][j][r][s]))*mono[a][r]*mono[b][s];
                if(i==j && a==b)single[i][a][l]=t%p;
                if(i!=j)duo[i][j][a][b][l]=6*t%p;
            }
    }
}

// Use a row of the quartic equations annihilating the all-distinct monomial.
struct Row {
    int s,t,a,b;
    Row(Triple K) {
        s=0; t=1; a=1; b=0;
        if(K[0]){a=K[1];b=p-K[0];}
    }
    int operator()(Triple X){return (a*X[s]+b*X[t])%p;}
};

int64_t tested, survivors;
int idx[4];
void hist(int *s,int *r){
    int f[224];
    for(int x=0;x<224;x++){
        int z=0;
        for(int i=0;i<4;i++)z+=r[i]*val[idx[i]][s[i]][x];
        f[x]=z%p;
    }
    tested++;
    for(auto &split:pairs){
        int H[p]={};
        for(auto &uv:split[0])H[(f[uv[0]]+f[uv[1]])%p]++;
        for(auto &uv:split[1])H[(2*p-f[uv[0]]-f[uv[1]])%p]--;
        for(int h:H)if(h)return;
    }
    survivors++;
}

// y_i are squared amplitudes and y_0=1. Test the remaining quartic equations.
void trial(int *s, Triple *K, Triple cap, int y1, int y2, int y3){
    if((y2?!rt[y2]:s[2]!=0) || (y3?!rt[y3]:s[3]!=0))return;
    int signs=3;
    for(int l=0;l<3;l++){
        int v=K[0][l]+K[1][l]*y1+K[2][l]*y2+K[3][l]*y3
            +y1*(K[4][l]*y1+K[5][l]*y2+K[6][l]*y3)
            +y2*(K[7][l]*y2+K[8][l]*y3)+y3*y3*K[9][l];
        int w=cap[l]*rt[y1]*rt[y2]*rt[y3];
        if((v+w)%p)signs&=2;
        if((v-w)%p)signs&=1;
        if(!signs)return;
    }
    // Every choice of signs survives to the final test if its product is allowed.
    for(int mask=0;mask<8;mask++){
        int r[]={1,rt[y1],rt[y2],rt[y3]}, h=1;
        for(int i=1;i<=3;i++)if(mask & (1<<(i-1))){
            if(!r[i]){h=0;break;}
            r[i]=p-r[i]; h=3-h;
        }
        if(h&signs)hist(s,r);
    }
}

void solve(int *s, Triple *K, Triple cap){
    Row R(cap);
    // y_3=u+v*y_1+w*y_2 from the anisotropic quadratic.
    int k=p-inv[quad[s[3]]];
    int u=k*quad[s[0]]%p, v=k*quad[s[1]]%p, w=k*quad[s[2]]%p;
    int a=R(K[3]),b=R(K[6]),c=R(K[8]),e=R(K[9]);
    int A=(R(K[0])+a*u+e*u*u)%p;
    int B=(R(K[1])+a*v+b*u+2*e*u*v)%p;
    int C=(R(K[4])+b*v+e*v*v)%p;
    int D=(R(K[2])+a*w+c*u+2*e*u*w)%p;
    int E=(R(K[5])+b*w+c*v+2*e*v*w)%p;
    int F=(R(K[7])+c*w+e*w*w)%p;
    for(int i=0;i<35+int(s[1]==0);i++){
        int y1=squares[i];
        int z=roots[F][(D+E*y1)%p][(A+y1*(B+C*y1))%p];
        if(!z)continue;
        if(z==65535){
            for(int y2:squares)trial(s,K,cap,y1,y2,(u+v*y1+w*y2)%p);
        } else while(z){
            int y2=(z&255)-1;z>>=8;
            trial(s,K,cap,y1,y2,(u+v*y1+w*y2)%p);
        }
    }
}

void run(){
    tested=survivors=0;
    for(auto &x:idx)x=read();
    int cross[16][3]={};
    for(int l=0;l<3;l++)for(int t=0;t<2;t++)for(auto &uv:pairs[l][t])
        for(int mask=0;mask<16;mask++){
            int z=t?-24:24;
            for(int i=0;i<4;i++){
                int r=2*idx[i]+((mask>>i)&1);
                z=z*(basis[uv[0]][r]+basis[uv[1]][r])%p;
            }
            cross[mask][l]+=z;
        }
    for(auto &row:cross)for(auto &x:row)x=mod(x);
    int s[4];
    int a=idx[0],b=idx[1],c=idx[2],e=idx[3];
    Triple K[10];
    for(s[0]=0;s[0]<d;s[0]++){
        K[0]=single[a][s[0]];
        for(s[1]=0;s[1]<d;s[1]++){
            K[1]=duo[a][b][s[0]][s[1]];
            K[4]=single[b][s[1]];
            for(s[2]=0;s[2]<d;s[2]++){
                K[2]=duo[a][c][s[0]][s[2]];
                K[5]=duo[b][c][s[1]][s[2]];
                K[7]=single[c][s[2]];
                int P[2][3]={};
                for(int mask=0;mask<16;mask++){
                    int w=1;
                    for(int i=0;i<3;i++)w=w*dir(s[i],(mask>>i)&1)%p;
                    for(int l=0;l<3;l++)P[mask>>3][l]+=w*cross[mask][l];
                }
                for(s[3]=0;s[3]<d;s[3]++){
                    K[3]=duo[a][e][s[0]][s[3]];
                    K[6]=duo[b][e][s[1]][s[3]];
                    K[8]=duo[c][e][s[2]][s[3]];
                    K[9]=single[e][s[3]];
                    Triple cap;
                    for(int l=0;l<3;l++)
                        cap[l]=(P[0][l]*dir(s[3],0)+P[1][l]*dir(s[3],1))%p;
                    solve(s,K,cap);
                }
            }
        }
    }
    printf("%d%d%d%d %lld %lld\n",a,b,c,e,(long long)tested,(long long)survivors);
    fflush(stdout);
    assert(!survivors);
}

int main(){
    init();
    for(int i=0;i<5;i++)run();
}
