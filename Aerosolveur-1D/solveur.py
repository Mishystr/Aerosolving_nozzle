import numpy as np
from physics import AeroConstants, get_energy_total, get_temperature

def compute_next_step1D(rho, u, P, dx, dt, isleftfixed, isrightfixed):
    gamma = AeroConstants.GAMMA
    
    # 1. Variables conservatives
    mom = rho * u
    Et = get_energy_total(rho, u, P, gamma)
    
    # 2. Flux (Upwind)
    u_int = 0.5 * (u[:-1] + u[1:])
    
    # Flux de masse
    f_mass = np.where(u_int > 0, rho[:-1]*u[:-1], rho[1:]*u[1:])
    # Flux de quantité de mouvement
    f_mom = np.where(u_int > 0, rho[:-1]*u[:-1]**2 + P[:-1], rho[1:]*u[1:]**2 + P[1:])
    # Flux d'énergie
    f_ene = np.where(u_int > 0, (Et[:-1]+P[:-1])*u[:-1], (Et[1:]+P[1:])*u[1:])
    
    # 3. Mise à jour
    new_rho = rho.copy()
    new_mom = mom.copy()
    new_Et = Et.copy()
    
    inv_dx = dt / dx
    new_rho[1:-1] -= inv_dx * (f_mass[1:] - f_mass[:-1])
    new_mom[1:-1] -= inv_dx * (f_mom[1:] - f_mom[:-1])
    new_Et[1:-1]  -= inv_dx * (f_ene[1:] - f_ene[:-1])
    
    
    
    # On applique le même lissage aux 3 variables pour la cohérence
    for arr in [new_rho, new_mom, new_Et]:
        arr[1:-1] = 0.99 * arr[1:-1] + 0.005 * (arr[2:] + arr[:-2])
        # Conditions aux limites (Sortie libre)
    
    #conditions aux limites
    if isleftfixed:
        #Si on à quelque chose comme un reservoir a rho, rhoU et e constant, entrée fixe
        new_rho[0] = rho[0]
        new_mom[0] = mom[0]
        new_Et[0] = Et[0]
    else:
        #si on a une entrée libre
        new_rho[0] = new_rho[1]
        new_mom[0] = new_mom[1]
        new_Et[0] = new_Et[1]

    if isrightfixed:
        #Si on à quelque chose comme un reservoir a rho, rhoU et e constant, entrée fixe
        new_rho[-1] = rho[-1]
        new_mom[-1] = mom[-1]
        new_Et[-1] = Et[-1]
    else:
        #si on a une entrée libre
        new_rho[-1] = new_rho[-2]
        new_mom[-1] = new_mom[-2]
        new_Et[-1] = new_Et[-2]

    # Sécurité
    new_rho = np.maximum(new_rho, 1e-6)
    new_Et = np.maximum(new_Et, 1e-1)
    
    # Retour aux variables primitives
    new_u = new_mom / new_rho
    new_P = (gamma - 1) * (new_Et - 0.5 * new_rho * new_u**2)
    new_P = np.maximum(new_P, 1e-1)
    
    T = get_temperature(new_P, new_rho)

    return new_rho, new_u, new_P, T





def compute_next_step1D_Area(rho, u, P, dx, dt, isleftfixed, isrightfixed, Area):
    gamma = AeroConstants.GAMMA
    
    # 1. Variables conservatives
    momA = rho * u * Area
    rhoA = rho*Area
    Et = get_energy_total(rho, u, P, gamma)
    EtA = Et*Area

    # 2. Flux (Upwind)
    u_int = 0.5 * (u[:-1] + u[1:])
    
    # Flux de masse
    f_mass = np.where(u_int > 0, rho[:-1]*u[:-1]*Area[:-1], rho[1:]*u[1:]*Area[1:])
    # Flux de quantité de mouvement
    f_mom = np.where(u_int > 0, (rho[:-1]*u[:-1]**2 + P[:-1])*Area[:-1], (rho[1:]*u[1:]**2 + P[1:])*Area[1:])

    # Flux d'énergie
    f_ene = np.where(u_int > 0, (Et[:-1]+P[:-1])*u[:-1]*Area[:-1], (Et[1:]+P[1:])*u[1:]*Area[1:])
    
    # 3. Mise à jour
    new_rhoA = rhoA.copy()
    new_momA = momA.copy()
    new_EtA = EtA.copy()
    
    inv_dx = dt / dx
    new_rhoA[1:-1] -= inv_dx * (f_mass[1:] - f_mass[:-1])
    new_momA[1:-1] -= inv_dx * (f_mom[1:] - f_mom[:-1]) - P[1:-1]*inv_dx*(Area[2:]-Area[:-2])/2 #on divise par 2 l'aire car entre Ai+1 et Ai-1 on a 2dx
    new_EtA[1:-1]  -= inv_dx * (f_ene[1:] - f_ene[:-1])
    
    
    
    # On applique le même lissage aux 3 variables pour la cohérence
    for arr in [new_rhoA, new_momA, new_EtA]:
        arr[1:-1] = 0.99 * arr[1:-1] + 0.005 * (arr[2:] + arr[:-2])
        # Conditions aux limites (Sortie libre)
    
    #conditions aux limites
    if isleftfixed:
        new_momA[0] = 0           # Vitesse nulle (l'air ne traverse pas)
        new_rhoA[0] = new_rhoA[1] # La densité "s'appuie" sur la paroi
        new_EtA[0]  = new_EtA[1]  # L'énergie aussi
    else:
        #si on a une entrée libre
        new_rhoA[0] = new_rhoA[1]
        new_momA[0] = new_momA[1]
        new_EtA[0] = new_EtA[1]

    if isrightfixed:
        new_momA[-1] = 0           # Vitesse nulle (l'air ne traverse pas)
        new_rhoA[-1] = new_rhoA[-2] # La densité "s'appuie" sur la paroi
        new_EtA[-1]  = new_EtA[-2]  # L'énergie aussi
    else:
        #si on a une entrée libre
        new_rhoA[-1] = new_rhoA[-2]
        new_momA[-1] = new_momA[-2]
        new_EtA[-1] = new_EtA[-2]

    # Sécurité
    new_rho = np.maximum(new_rhoA, 1e-6)/Area
    new_Et = np.maximum(new_EtA, 1e-1)/Area
    
    # Retour aux variables primitives
    new_u = new_momA / new_rhoA
    new_P = (gamma - 1) * (new_Et - 0.5 * new_rho * new_u**2)
    new_P = np.maximum(new_P, 1e-1)
    
    T = get_temperature(new_P, new_rhoA/Area)

    return new_rho, new_u, new_P, T