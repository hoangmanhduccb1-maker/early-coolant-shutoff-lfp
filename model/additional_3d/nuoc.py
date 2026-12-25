import os
rho,cp,mu,k=map(float,os.environ["NUOCV"].split(","));Pr=mu*cp/k
