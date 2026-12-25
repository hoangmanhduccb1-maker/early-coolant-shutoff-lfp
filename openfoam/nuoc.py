"""Tinh chat glycol 50% khoi luong (CoolProp, INCOMP::MEG-50%), dung chung cho make_tam.py, chay_tam.py va giai_lien.py.
Mac dinh lay o 29 C, bang nhiet do nuoc vao. Dat bien moi truong NUOC=20 de lap lai cac lan chay cu (tinh chat o 20 C)."""
import os
B={'10':(1070.0208844959745, 3258.4108364400713, 0.005256507893651506, 0.38296279315618814),
   '29':(1059.9612448948917,3358.501345199281,0.0028067852014770694,0.39472823131076745),
   '20':(1064.9286628284199,3312.041903744158,0.0036932114311448963,0.0036932114311448963*3312.041903744158/31.43292505528321)}
rho,cp,mu,k=B[os.environ.get('NUOC','10')];Pr=mu*cp/k
