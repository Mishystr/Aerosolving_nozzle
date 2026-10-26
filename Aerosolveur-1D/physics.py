from math import sqrt, exp
import numpy as np

class AeroConstants:
    """Constantes thermodynamiques pour l'air standard (Gaz Parfaits)."""
    
    # Rapport des capacités thermiques (adiabatique)
    # Sans unité, ~1.4 pour l'air diatomique
    GAMMA = 1.4
    
    # Constante gaz parfaits (J / (mol·K))
    R = 8.314

    # Masse molaire de l'air à pression constante (Kg/mol)
    M_mol = 29e-3

    # Constante spécifique des gaz pour l'air (J / (kg·K))
    # R_specific = R_universel / Masse_molaire_air
    R_SPECIFIC = 287.05
    
    # Capacité thermique à pression constante (J / (kg·K))
    # Cp = (gamma * R) / (gamma - 1)
    CP = 1004.5
    
    # Capacité thermique à volume constant (J / (kg·K))
    # Cv = R / (gamma - 1)
    CV = 717.5



class AmbientConditions:
    """Conditions au niveau de la mer (Standard Sea Level)."""
    
    P_SL = 101325.0  # Pression (Pa)
    T_SL = 288.15    # Température (K)
    RHO_SL = 1.225   # Masse volumique (kg/m3)
    A_SL = 340.3     # Vitesse du son (m/s)

def get_dynamic_viscosity(T):
    """
    Calcule la viscosité dynamique mu (Pa.s) selon la loi de Sutherland.
    Valable pour l'air.
    """
    MU_REF = 1.716e-5  # Viscosité de référence (kg/m.s)
    T_REF = 273.15     # Température de référence (K)
    S = 110.4          # Constante de Sutherland (K)
    
    return MU_REF * (T / T_REF)**1.5 * (T_REF + S) / (T + S)

def get_pressure(rho, u, Et, gamma = 1.4):
    """
    Calcule la pression (Pa) en fonction de l'energie interne massique et la masse volumique.
    Valable pour l'air.
    """
# P = (gamma - 1) * (Et_totale - Et_cinétique)
    e_cinetique = 0.5 * rho * u**2
    return (gamma - 1) * (Et - e_cinetique)

def get_energy_total(rho, u, P, gamma=1.4):
    """
    Calcule l'énergie totale volumique (J/m3) - Utile pour l'initialisation.
    """
    e_interne_vol = P / (gamma - 1)
    e_cinetique_vol = 0.5 * rho * u**2
    return e_interne_vol + e_cinetique_vol

def get_sound_speed(t, gamma= 1.4, R_Specific =  287.05):
    """
    Calcule la vitesse du son en fonction de la température.
    Valable pour l'air.
    """
    return np.sqrt(t*R_Specific*gamma)

def get_temperature(P, rho, R_Specific =  287.05):
    """
    Calcule la température absolue de l'air en fonction de la masse volumique et de la pression.
    Valable pour l'air.
    """
    return P/(R_Specific*rho)

def get_massflow(rho, u , Area):
    """
    Calcule le débit massique en fonction de la vitesse, la masse volumique et l'aire de la tuyère
    Valable pour tout les gazs
    """
    return rho*u*Area

def get_pressure_alt(P_ground, T_ground, h):
    """
    Calcule la pression atmosphérique à une altitude donnée
    """
   
    return P_ground*exp(-h*AeroConstants.M_mol*9.81/AeroConstants.R/T_ground)

def get_thrust(P, P_ambient, Area, mass_flow, u , u_mvmt):
    """
    Calcule la poussée de notre moteur en fonction des pressions et vitesses de sortie
    """
    return (P[-1]-P_ambient)*Area[-1] + mass_flow[-1]*(u[-1] - u_mvmt)