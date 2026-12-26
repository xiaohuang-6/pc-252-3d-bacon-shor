#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
static constexpr uint32_t STATES = 1u << 22;
static constexpr std::array<int, 2> PINNED = {0, 2};
static constexpr std::array<int, 3> PARITY = {8, 17, 26};
static std::array<int, 22> FREE_BITS;
static std::array<std::pair<int, int>, 36> XX_EDGES;
static std::array<uint32_t, 2> Z_STAB;
static void init_model() {
    int k=0; for (int b=0;b<27;++b) if (b!=0&&b!=2&&b!=8&&b!=17&&b!=26) FREE_BITS[k++]=b;
    int ix=0; for (int x=0;x<3;++x) for (int y=0;y<3;++y) for (int z=0;z<3;++z) {
        int s=9*x+3*y+z; if (x<2) XX_EDGES[ix++]={s,s+9}; if (y<2) XX_EDGES[ix++]={s,s+3};
    }
    for (int i=0;i<2;++i){uint32_t m=0;for(int b=0;b<27;++b)if(b%3==i||b%3==i+1)m|=1u<<b;Z_STAB[i]=m;}
}
static inline uint32_t unpack_cfg(uint32_t p, int sec){
    uint32_t c=0; for(int o=0;o<22;++o)c|=((p>>o)&1u)<<FREE_BITS[o];
    for(int x=0;x<3;++x){uint32_t q=(c>>(9*x))&255u;q^=q>>4;q^=q>>2;q^=q>>1;c|=((q^((sec>>x)&1u))&1u)<<PARITY[x];}
    return c;
}
static inline uint32_t pack_cfg(uint32_t c){
    for(int i=0;i<2;++i)if(c&(1u<<PINNED[i]))c^=Z_STAB[i];
    uint32_t o=0;for(int f=0;f<22;++f)o|=((c>>FREE_BITS[f])&1u)<<f;return o;
}
static inline uint32_t perm(uint32_t c,bool fx,bool fy,bool fz){
    uint32_t o=0;for(int x=0;x<3;++x)for(int y=0;y<3;++y)for(int z=0;z<3;++z)
        o|=((c>>(9*x+3*y+z))&1u)<<(9*(fx?2-x:x)+3*(fy?2-y:y)+(fz?2-z:z));return o;
}
static inline uint8_t cfg_diag(uint32_t c){
    int d=72;for(int e=0;e<36;++e)d-=2*int(((c>>XX_EDGES[e].first)^(c>>XX_EDGES[e].second))&1u);return uint8_t(d);
}
static void audit(int sec, bool sx, double rho, double t0, double t1) {
    std::vector<uint32_t> canon(STATES);
    for (uint32_t i=0;i<STATES;++i){
        uint32_t c=unpack_cfg(i,sec),b=i;
        for(int fx=0;fx<=(sx?1:0);++fx)for(int fy=0;fy<=1;++fy)for(int fz=0;fz<=1;++fz)
            if(fx||fy||fz) b=std::min(b,pack_cfg(perm(c,fx,fy,fz)));
        canon[i]=b;
    }
    std::vector<uint32_t> oid(STATES); std::vector<uint8_t> sz, dg; uint32_t n=0;
    for(uint32_t i=0;i<STATES;++i){
        if(canon[i]==i){oid[i]=n++;sz.push_back(1);dg.push_back(cfg_diag(unpack_cfg(i,sec)));}
        else{uint32_t k=oid[canon[i]];oid[i]=k;sz[k]++;}
    }
    std::vector<double> v(n);
    std::ifstream("v"+std::to_string(sec)+"_orb.f64",std::ios::binary).read((char*)v.data(),n*8);
    double vm=*std::max_element(v.begin(),v.end());
    double s=4294967295.0/vm;
    double sv=0, sv2=0, s_half=0;
    for(uint32_t i=0;i<n;++i){
        sv += double(sz[i])*v[i];
        sv2 += double(sz[i])*v[i]*v[i];
        s_half += double(sz[i])*v[i]*0.5*(rho - double(dg[i]));
    }
    // Check note: <v, f> = sum_states v_i f_i, and if v is normalized to sv2=1, budget = |t - rho|*s
    double b0 = std::abs(t0 - rho)*s*sv2;
    double b1 = std::abs(t1 - rho)*s*sv2;
    std::cout << "Sector " << sec << ": sum(v)=" << sv << " sum(v^2)=" << sv2
              << " s=" << s << "\n  EXACT budget(d=0)=" << b0 << "  budget(d=1)=" << b1
              << "\n  EXACT <v, 0.5*(rho-d)> = " << s_half
              << "\n  RATIO budget(d=0)/random_slack = " << (b0 / s_half)
              << "\n  RATIO budget(d=1)/random_slack = " << (b1 / s_half) << "\n";
}
int main(){
    init_model();
    audit(0, true,  77.90012671828683, 77.900127, 77.900128);
    audit(1, false, 77.57187826945991, 77.571878, 77.571877);
}
