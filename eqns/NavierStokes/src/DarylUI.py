#!/usr/bin/python
# -*- coding: utf-8 -*-
#
# INTERFACE CONSOLE POUR DARYL3D
# Version 2.1
# Auteur : Roland Rivard 2009
#
# Cette interface a pour objectif de permettre une ecriture 
# facile des fichier .data necessaire a la definition d'un 
# probleme pour le code Daryl3D.
#
# REMARQUE:
# Cette interface est construite sur les bases de 
# Urwid BigText example program
#    Copyright (C) 2004-2007  Ian Ward
#
#

import sys
import urwid
import urwid.raw_display
import rules

Blank = urwid.Divider()
BlankTitle = urwid.Text( [('important',"")])

#========================================================================================#
#                                                                                        #
#========================================================================================#
class DarylDisplay:
# SELECTION DES COULEUR DE L'INTERFACE
	palette1 = [
		('body',         'white',      'black', 'standout'),
		('header',       'white',      'light blue',   'bold'),
		('footer',       'white',      'light blue',  'bold'),
		('subtitle',       'white',      'black',  'bold'),
		('important','dark blue','black',('standout','underline')),
		('warning','dark red','black',('standout','underline')),
		('button normal', 'white',      'black', 'standout'),
		('button select', 'white',      'black'),
		('button disabled','light gray','black'),
		('disabled','light gray','black'),
		('edit',         'white',      'black')
		]

        palette2 = [
                ('body',         'black',      'light gray', 'standout'),
                ('header',       'white',      'dark blue',   'bold'),
                ('footer',       'white',      'dark blue',  'bold'),
		('subtitle',       'white',      'light gray',  'bold'),
                ('important','dark blue','light gray',('standout','underline')),
                ('warning','dark red','light gray',('standout','underline')),
                ('button normal', 'black',      'light gray', 'standout'),
                ('button select', 'black',      'light gray'),
                ('button disabled','dark gray','light gray'),
                ('disabled','dark gray','light gray'),
                ('edit',         'black',      'light gray')
                ]

	palette = palette2
		
# FONCTION POUR LA CREATION DE BOUTTON RADIO ACTIFS ET INACTIFS
	def create_radio_button(self, group, label, state, fn):
		w = urwid.RadioButton(group, label, state, on_state_change=fn)
		w = urwid.AttrWrap(w, 'button normal', 'button select')
		return w

	def create_disabled_radio_button(self, label):
		w = urwid.Text("( ) " + label + " (a venir)")
		w = urwid.AttrWrap(w, 'button disabled')
		return w
	
# GESTION DES EVENEMENTS DES BOUTONS RADIOS
        def set_viscType0_event(self, rb, state):
                if state:
                        self.viscType0 = rb.get_label() 
                        
        def set_viscType1_event(self, rb, state):
                if state:
                        self.viscType1 = rb.get_label()
                        
	def set_elType_event(self, rb, state):
		if state:
			self.elType = rb.get_label()
			
	def set_problem_event(self, rb, state):
		if state:
			self.problem = rb.get_label()
                        
        def set_RecType_event(self, rb, state):
                if state:
                        self.RecType = rb.get_label() 
			
	def set_UStabilize_event(self, rb, state):
		if state:
			self.UStabilize = '.true.'
                        self.PStabilize = '.true.'
		else:
			self.UStabilize = '.false.'
                        self.PStabilize = '.false.'
			
	def set_UStabType_event(self, rb, state):
		if state:
			self.UStabType = rb.get_label()
			self.PStabType = 'PSPG'
			
	def set_thermic_event(self, rb, state):
		if state:
			self.thermic = '.true.'
		else:
			self.thermic    = '.false.'
			self.TStabilize = '.false.'
			self.ViscDiss   = '.false.'
			
	def set_ViscDiss_event(self, rb, state):
		if state:
			self.ViscDiss = '.true.'
		else:
			self.ViscDiss = '.false.'
			
			
	def set_TStabilize_event(self, rb, state):
		if state:
			self.TStabilize = '.true.'
		else:
			self.TStabilize = '.false.'
			
	def set_TStabType_event(self, rb, state):
		if state:
			self.TStabType = rb.get_label()
			
	def set_multiphase_event(self, rb, state):
		if state:
			self.multiphase = '.true.'
		else:
			self.multiphase = '.false.'
                        self.SurfTens   = '.false.'
			self.FStabilize = '.false.'
			self.DG = '.false.'
			self.SL = '.false.'

        def set_SurfTens_event(self, rb, state):
                if state:
                        self.SurfTens = '.true.'
                else:
                        self.SurfTens = '.false.'
	
	def set_loicomportement_event(self, rb, state):
		if state:
			self.loicomportement = '.true.'
		else:
			self.loicomportement = '.false.'
			self.LCSL = '.false.'

	def set_Gravity_event(self, rb, state):
                if state:
                        self.Gravity = '.true.'
                else:
                        self.Gravity = '.false.'
                        
	def set_Coriolis_event(self, rb, state):
                if state:
                        self.Coriolis = '.true.'
                else:
                        self.Coriolis = '.false.'
                        
	def set_Centrifugal_event(self, rb, state):
                if state:
                        self.Centrifugal = '.true.'
                else:
                        self.Centrifugal = '.false.'
                        
	def set_PrintViscosity_event(self, rb, state):
                if state:
                        self.PrintViscosity = '.true.'
                else:
                        self.PrintViscosity = '.false.'
                        
	def set_PrintDensity_event(self, rb, state):
                if state:
                        self.PrintDensity = '.true.'
                else:
                        self.PrintDensity = '.false.'
                        
        def set_PrintViscTurb_event(self, rb, state):
                if state:
                        self.PrintViscTurb = '.true.'
                else:
                        self.PrintViscTurb = '.false.'     
                        
	def set_PrintCkCoeff_event(self, rb, state):
                if state:
                        self.PrintCkCoeff = '.true.'
                else:
                        self.PrintCkCoeff = '.false.'
                        
        def set_PrintCvCoeff_event(self, rb, state):
                if state:
                        self.PrintCvCoeff = '.true.'
                else:
                        self.PrintCvCoeff = '.false.'        
                        
	def set_PrintaTCoeff_event(self, rb, state):
                if state:
                        self.PrintaTCoeff = '.true.'
                else:
                        self.PrintaTCoeff = '.false.'
                        
	def set_PrintCurvature_event(self, rb, state):
                if state:
                        self.PrintCurvature = '.true.'
                else:
                        self.PrintCurvature = '.false.'
	
	def set_PrintCapForce_event(self, rb, state):
                if state:
                        self.PrintCapForce = '.true.'
                else:
                        self.PrintCapForce = '.false.'
                        
	def set_PrintVorticity_event(self, rb, state):
                if state:
                        self.PrintVorticity = '.true.'
                else:
                        self.PrintVorticity = '.false.'
                        
	def set_PrintGammaU_event(self, rb, state):
                if state:
                        self.PrintGammaU = '.true.'
                else:
                        self.PrintGammaU = '.false.'
                        
	def set_PrintDivU_event(self, rb, state):
                if state:
                        self.PrintDivU = '.true.'
                else:
                        self.PrintDivU = '.false.'
                        
	def set_PrintCPHull_event(self, rb, state):
                if state:
                        self.PrintCPHull = '.true.'
                else:
                        self.PrintCPHull = '.false.'
	
	def set_FStabilize_event(self, rb, state):
		if state:
			self.FStabilize = '.true.'
		else:
			self.FStabilize = '.false.'
			
	def set_FStabType_event(self, rb, state):
		if state:
			self.FStabType = rb.get_label()
			
	def set_unsteady_event(self, rb, state):
		if state:
			self.unsteady = '.true.'
		else:
			self.unsteady = '.false.'
		
	def set_TimeScheme_event(self, rb, state):
		if state:
			self.TimeScheme = rb.get_label()
	
	def set_order_event(self, rb, state):
		if state:
			self.order = rb.get_label()

	def set_deltaType_event(self, rb, state):
		if state:
			self.deltaType = rb.get_label()
			
	def set_bdfoption_event(self, rb, state):
		if state:
			if rb.get_label().upper() == 'STANDARD':
				self.adapt     = '.FALSE.'
				self.dtRestart = '.FALSE.'
			elif rb.get_label().upper() == 'ADAPTATIF':
				self.adapt     = '.TRUE.'
				self.dtRestart = '.FALSE.'
			else:
				self.adapt     = '.TRUE.'
				self.dtRestart = '.TRUE.'
				
        def set_LES_event(self, rb, state):
                if state:
                        self.LES = '.true.'
                else:
                        self.LES = '.false.'
			
	def set_EddyType_event(self, rb, state):
                if state:
                        self.EddyType = rb.get_label()
			
	def set_LPrecond_event(self, rb, state):
		if state:
			self.LPrecond = '.true.'
		else:
			self.LPrecond = '.false.'
			
	def set_RPrecond_event(self, rb, state):
		if state:
			self.RPrecond = '.true.'
		else:
			self.RPrecond = '.false.'
				
	def set_LPType_event(self, rb, state):
		if state:
			self.LPType = rb.get_label()
			
	def set_RPType_event(self, rb, state):
		if state:
			self.RPType = rb.get_label()

        def set_Reordering_event(self, rb, state):
                if state:
                        self.Reordering = '.true.'
                else:
                        self.Reordering = '.false.'
			
	def set_solver_event(self, rb, state):
		if state:
			self.solver = rb.get_label().strip().upper()
			if(self.solver.upper() == 'PDS' or self.solver.upper() == 'UMF'):
				self.krylov    = '.false.'
				self.pkrylov   = '.false.'
				self.LPrecond  = '.false.'
				self.RPrecond  = '.false.'
				
			elif(self.solver.upper() == 'CG' or self.solver.upper() == 'MINRES' or self.solver.upper() == 'SYMMLQ'):
				self.krylov    = '.true.'
				self.pkrylov   = '.false.'
				self.LPrecond  = '.false.'
				self.RPrecond  = '.false.'
				
			elif(self.solver.upper() == 'PCG' or self.solver.upper() == 'PMINRES' or self.solver.upper() == 'PSYMMLQ'):
				self.krylov    = '.false.'
				self.pkrylov   = '.true.'
				self.LPrecond  = '.false.'
				self.RPrecond  = '.false.'
			
			elif(self.solver.upper() == 'PBICGSTAB' or self.solver.upper() == 'PTFQMR' or self.solver.upper() == 'PCGS'
			or self.solver.upper() == 'PBICG' or self.solver.upper() == 'PBICGSTAB2' or self.solver.upper() == 'PLSQR'
			or self.solver.upper() == 'PQMR' or self.solver.upper() == 'PGMRES' or self.solver.upper() == 'PGCR'):
				self.krylov    = '.false.'
				self.pkrylov   = '.true.'
				
			else:
				self.krylov    = '.true.'
				self.pkrylov   = '.false.'

	def set_DG_event(self, rb, state):
		if state:
			self.DG = '.true.'
		else:
			self.DG = '.false.'

	def set_SlopeLimiter_event(self, rb, state):
		if state:
			self.SlopeLimiter = '.true.'
		else:
			self.SlopeLimiter = '.false.'

	def set_SLType_event(self, rb, state):
		if state:
			self.SLType = rb.get_label()

	def set_LCSlopeLimiter_event(self, rb, state):
		if state:
			self.LCSlopeLimiter = '.true.'
		else:
			self.LCSlopeLimiter = '.false.'

	def set_LCSLType_event(self, rb, state):
		if state:
			self.LCSLType = rb.get_label()

	def set_LCMType_event(self, rb, state):
		if state:
			self.LCMType = rb.get_label()
	
	def set_LCFType_event(self, rb, state):
		if state:
			self.LCFType = rb.get_label()
			
# CREATION D'UN ESPACE D'EDITION
	def create_edit(self, label, text, fn):
		w = urwid.Edit(label, text)
		urwid.connect_signal(w, 'change', fn)
		fn(w, text)
		w = urwid.AttrWrap(w, 'edit')
		return w
	
# FONCTIONS POUR LA GESTION DES EVENEMENTS DANS UNE ZONE D'EDITION DONNEE
	def edit_filename_event(self, w, text):
		self.dataFilename = text
		
	def edit_du_event(self, w, text):
		self.dU = text
	
	def edit_order_event(self, w, text):
		self.order = text
		
	def edit_dt_event(self, w, text):
		self.dt = text
		
	def edit_ratio0_event(self, w, text):
		self.ratio0 = text
		
	def edit_dtRtol_event(self, w, text):
		self.dtRtol = text
		
	def edit_dtAtol_event(self, w, text):
		self.dtAtol = text
		
	def edit_nbTimeStep_event(self, w, text):
		self.nbTimeStep = text
                
        def edit_epsilon_event(self, w, text):
                self.epsilon = text
		
	def edit_FDIFFTOL_event(self, w, text):
                self.FDIFFTOL = text
                
        def edit_gamma_event(self, w, text):
                self.gamma = text
                
        def edit_epsP_event(self, w, text):
                self.epsP = text
                
	def edit_epsL_event(self, w, text):
                self.epsL = text
                
        def edit_LEVEL_event(self, w, text):
                self.LEVEL = text
	
	def edit_nu0_event(self, w, text):
		self.nu0 = text
		
	def edit_eta0_event(self, w, text):
		self.eta0 = text
		
	def edit_CYm0_event(self, w, text):
		self.CYm0 = text
		
	def edit_CYn0_event(self, w, text):
		self.CYn0 = text
		
	def edit_lambda0_event(self, w, text):
		self.lambda0 = text
		
	def edit_etaV0_event(self, w, text):
		self.etaV0 = text
		
	def edit_epsV0_event(self, w, text):
		self.epsV0 = text
		
	def edit_lambdaV0_event(self, w, text):
		self.lambdaV0 = text
		
	def edit_alphaV0_event(self, w, text):
		self.alphaV0 = text
		
	def edit_rho0_event(self, w, text):
		self.rho0 = text
		
	def edit_Cv0_event(self, w, text):
		self.Cv0 = text
		
	def edit_Ck0_event(self, w, text):
		self.Ck0 = text
		
	def edit_nu1_event(self, w, text):
		self.nu1 = text
		
	def edit_eta1_event(self, w, text):
		self.eta1 = text
		
	def edit_CYm1_event(self, w, text):
		self.CYm1 = text
		
	def edit_CYn1_event(self, w, text):
		self.CYn1 = text
		
	def edit_lambda1_event(self, w, text):
		self.lambda1 = text
		
	def edit_etaV1_event(self, w, text):
		self.etaV1 = text
		
	def edit_epsV1_event(self, w, text):
		self.epsV1 = text
		
	def edit_lambdaV1_event(self, w, text):
		self.lambdaV1 = text
		
	def edit_alphaV1_event(self, w, text):
		self.alphaV1 = text
		
	def edit_rho1_event(self, w, text):
		self.rho1 = text
		
	def edit_Cv1_event(self, w, text):
		self.Cv1 = text
		
	def edit_Ck1_event(self, w, text):
		self.Ck1 = text
		
        def edit_Cs_event(self, w, text):
                self.Cs = text
                
        def edit_deltaWidth_event(self, w, text):
                self.deltaWidth = text
		
	def edit_Prt_event(self, w, text):
                self.Prt = text
                
	def edit_atol_event(self, w, text):
		self.atol = text
		
	def edit_rtol_event(self, w, text):
		self.rtol = text
		
	def edit_maxTol_event(self, w, text):
		self.maxTol = text
		
	def edit_duTol_event(self, w, text):
		self.duTol = text
		
	def edit_resTol_event(self, w, text):
		self.resTol = text
		
	def edit_Maxfil_event(self, w, text):
		self.Maxfil = text
		
	def edit_maxPicard_event(self, w, text):
		self.maxPicard = text
		
	def edit_maxNewton_event(self, w, text):
		self.maxNewton = text
		
	def edit_duTolDG_event(self, w, text):
		self.duTolDG = text
		
	def edit_resTolDG_event(self, w, text):
		self.resTolDG = text
		
	def edit_maxIterDG_event(self, w, text):
		self.maxIterDG = text
                
        def edit_precdeg_event(self, w, text):
                self.precdeg = text
                
	def edit_A1_event(self, w, text):
                self.A1 = text
                
	def edit_A2_event(self, w, text):
                self.A2 = text
                
	def edit_A3_event(self, w, text):
                self.A3 = text
                
	def edit_A4_event(self, w, text):
                self.A4 = text
                
	def edit_A5_event(self, w, text):
                self.A5 = text
                
	def edit_A6_event(self, w, text):
                self.A6 = text
                
	def edit_A7_event(self, w, text):
                self.A7 = text
                
	def edit_A8_event(self, w, text):
                self.A8 = text

	def edit_A9_event(self, w, text):
                self.A9 = text
                
	def edit_A10_event(self, w, text):
                self.A10 = text
                
	def edit_A11_event(self, w, text):
                self.A11 = text
                
	def edit_A12_event(self, w, text):
                self.A12 = text
                
	def edit_A13_event(self, w, text):
                self.A13 = text
                
        def edit_A14_event(self, w, text):
                self.A14 = text
                
	def edit_A15_event(self, w, text):
                self.A15 = text
                
	def edit_A16_event(self, w, text):
                self.A16 = text
                
	def edit_A17_event(self, w, text):
                self.A17 = text
                
	def edit_A18_event(self, w, text):
                self.A18 = text
                
	def edit_A19_event(self, w, text):
                self.A19 = text
                
	def edit_A20_event(self, w, text):
                self.A20 = text
                
	def edit_A21_event(self, w, text):
                self.A21 = text
                
	def edit_A22_event(self, w, text):
                self.A22 = text
                
# INITIALISATION DU CONTENU DU FICHIER DATA
	def initDataFile(self):
		self.dataFilename   = ''
		self.equations      = 'NSE'
		self.elType         = 'P1B-P1-P1-P1'
		self.problem        = 'STOKES'
		self.thermic        = '.false.'
		self.unsteady       = '.false.'
		self.multiphase     = '.false.'
                self.LEVEL          = '2'
                self.epsilon        = '0.1d0'
		self.FDIFFTOL       = '1.0d6'
		self.epsP           = '1.0d-15'
		self.epsL           = '1.0d-15'
		self.Gravity        = '.false.'
		self.Centrifugal    = '.false.'
		self.Coriolis       = '.false.'
                self.SurfTens       = '.false.'
                self.ViscDiss       = '.false.'
                self.gamma          = '1.0d0'
                self.RecType        = 'DL2P'
		self.viscType0      = 'CONSTANT'
		self.nu0            = '1.0d0'
		self.eta0           = '1.0d0'
		self.CYm0           = '0.5d0'
		self.CYn0           = '2.0d0'
		self.lambda0        = '0.1588d0'
		self.etaV0          = '1.0d0'
		self.epsV0          = '1.0d0'
		self.lambdaV0       = '1.0d0'
		self.alphaV0        = '1.0d0'
		self.viscType1      = 'CONSTANT'
		self.nu1            = '1.0d0'
		self.eta1           = '1.0d0'
		self.CYm1           = '0.5d0'
		self.CYn1           = '2.0d0'
		self.lambda1        = '0.1588d0'
		self.etaV1          = '1.0d0'
		self.epsV1          = '1.0d0'
		self.lambdaV1       = '1.0d0'
		self.alphaV1        = '1.0d0'
                self.LES            = '.false.'
                self.EddyType       = 'SMAGORINSKY'
		self.Cs             = '0.1d-1'
		self.deltaWidth     = '0.1d0'
		self.Prt            = '0.87d0'
		self.rho0           = '1.0d0'
		self.rho1           = '1.0d0'
		self.Cv0            = '1.0d0'
		self.Cv1            = '1.0d0'
		self.Ck0            = '1.0d0'
		self.Ck1            = '1.0d0'
		self.A1             = '1.0d0'
		self.A2             = '1.0d0'
		self.A3             = '1.0d0'
		self.A4             = '1.0d0'
		self.A5             = '1.0d0'
		self.A6             = '1.0d0'
		self.A7             = '1.0d0'
		self.A8             = '1.0d0'
		self.A9             = '1.0d0'
		self.A10            = '1.0d0'
		self.A11            = '1.0d0'
		self.A12            = '1.0d0'
		self.A13            = '1.0d0'
		self.A14            = '1.0d0'
		self.A15            = '1.0d0'
		self.A16            = '1.0d0'
		self.A17            = '1.0d0'
		self.A18            = '1.0d0'
		self.A19            = '1.0d0'
		self.A20            = '1.0d0'
		self.A21            = '1.0d0'
		self.A22            = '1.0d0'
		self.UStabilize     = '.false.'
		self.UStabType      = 'SUPG'
		self.TStabilize     = '.false.'
		self.TStabType      = 'SUPG'
		self.FStabilize     = '.false.'
		self.FStabType      = 'SUPG'
		self.PStabilize     = '.false.'
		self.PStabType      = 'PSPG'
		self.solver         = 'PDS'
		self.krylov         = '.false.'
		self.pkrylov        = '.false.'
		self.LPrecond       = '.false.'
		self.LPType         = 'ILUO'
		self.RPrecond       = '.false.'
		self.RPType         = 'ILUO'
		self.Reordering     = '.false.'
		self.Maxfil         = '5'
		self.atol           = '1.0d-7'
		self.rtol           = '1.0d-6'
		self.maxTol         = '1.0d-1'
		self.maxPicard      = '15'
		self.maxNewton      = '10'
		self.duTol          = '1.0d-5'
		self.resTol         = '1.0d-6'
		self.du             = '1.0d-6'
		self.precdeg        = '7'
		self.TimeScheme     = 'BDF'
		self.order          = '2'
		self.adapt          = '.false.'
		self.dtRestart      = '.false.'
		self.dt             = '1.0d-1'
		self.ratio0         = '0.2d0'
		self.dtRtol         = '0.0d0'
		self.dtAtol         = '1.0d-3'
		self.nbTimeStep     = '10'
                self.PrintViscosity = '.false.'
		self.PrintDensity   = '.false.'
		self.PrintViscTurb  = '.false.'
		self.PrintCkCoeff   = '.false.'
		self.PrintCvCoeff   = '.false.'
		self.PrintaTCoeff   = '.false.'
		self.PrintCurvature = '.false.'
		self.PrintCapForce  = '.false.'
		self.PrintVorticity = '.false.'
		self.PrintGammaU    = '.false.'
		self.PrintDivU      = '.false.'
		self.PrintCPHull    = '.false.'
		self.DG             = '.false.'
		self.SlopeLimiter   = '.false.'
		self.SLType         = 'SL1'
		self.loicomportement= '.false.'
		self.LCMType        = 'MAXWELL'
		self.LCFType	    = 'MARCHAL-CROCHET'
		self.LCSlopeLimiter = '.false.'
		self.LCSLType       = 'SL1'
		self.duTolDG        = '1.0d-5'
		self.resTolDG       = '1.0d-6'
		self.maxIterDG      = '100'
		self.elType_buttons       = []
		self.problem_buttons      = []
                self.pression_buttons     = []
		self.thermic_buttons      = []
		self.unsteady_buttons     = []
		self.multiphase_buttons   = []
                self.RecType_buttons      = []
		self.TimeScheme_buttons = []
		self.order_buttons = []
		self.viscType0_buttons    = []
		self.viscType1_buttons    = []
                self.EddyType_buttons     = []
		self.deltaType_buttons    = []
		self.UStabilize_buttons   = []
		self.UStabType_buttons    = []
		self.TStabilize_buttons   = []
		self.TStabType_buttons    = []
		self.FStabilize_buttons   = []
		self.FStabType_buttons    = []
		self.PStabilize_buttons   = []
		self.PStabType_buttons    = []
		self.solver_buttons       = []
		self.LPrecond_buttons     = []
		self.LPType_buttons       = []
		self.RPrecond_buttons     = []
		self.RPType_buttons       = []
		self.Reordering_buttons   = []
		self.DG_buttons			  = []
		self.SlopeLimiter_buttons	  = []
		self.SLType_buttons  = []
		self.loicomportement_buttons   = []
		self.LCMType_buttons           = []
		self.LCFType_buttons           = []
		self.LCSlopeLimiter_buttons	  = []
		self.LCSLType_buttons  = []

# CHARGEMENT D'UN FICHIER DATA EN ENTREE
	def loadDataFile(self, filename):
		dataFile = open(filename+'.data', "r")
		self.dataFilename   = filename
		self.equations      = dataFile.readline().replace ( "\n", "" )
		self.elType         = dataFile.readline().replace ( "\n", "" )
		self.problem        = dataFile.readline().replace ( "\n", "" )
		self.thermic        = dataFile.readline().replace ( "\n", "" )
		self.unsteady       = dataFile.readline().replace ( "\n", "" )
		self.multiphase     = dataFile.readline().replace ( "\n", "" )
                self.LEVEL          = dataFile.readline().replace ( "\n", "" )
                self.epsilon        = dataFile.readline().replace ( "\n", "" )
		self.FDIFFTOL       = dataFile.readline().replace ( "\n", "" )
		self.epsP           = dataFile.readline().replace ( "\n", "" )
		self.epsL           = dataFile.readline().replace ( "\n", "" )
		self.Gravity        = dataFile.readline().replace ( "\n", "" )
		self.Centrifugal    = dataFile.readline().replace ( "\n", "" )
		self.Coriolis       = dataFile.readline().replace ( "\n", "" )
                self.SurfTens       = dataFile.readline().replace ( "\n", "" )
                self.ViscDiss       = dataFile.readline().replace ( "\n", "" )
                self.gamma          = dataFile.readline().replace ( "\n", "" )
                self.RecType        = dataFile.readline().replace ( "\n", "" )
		self.viscType0      = dataFile.readline().replace ( "\n", "" )
		self.nu0            = dataFile.readline().replace ( "\n", "" )
		self.eta0           = dataFile.readline().replace ( "\n", "" )
		self.CYm0           = dataFile.readline().replace ( "\n", "" )
		self.CYn0           = dataFile.readline().replace ( "\n", "" )
		self.lambda0        = dataFile.readline().replace ( "\n", "" )
		self.etaV0          = dataFile.readline().replace ( "\n", "" )
		self.epsV0          = dataFile.readline().replace ( "\n", "" )
		self.lambdaV0       = dataFile.readline().replace ( "\n", "" )
		self.viscType1      = dataFile.readline().replace ( "\n", "" )
		self.nu1            = dataFile.readline().replace ( "\n", "" )
		self.eta1           = dataFile.readline().replace ( "\n", "" )
		self.CYm1           = dataFile.readline().replace ( "\n", "" )
		self.CYn1           = dataFile.readline().replace ( "\n", "" )
		self.lambda1        = dataFile.readline().replace ( "\n", "" )
		self.etaV1          = dataFile.readline().replace ( "\n", "" )
		self.epsV1          = dataFile.readline().replace ( "\n", "" )
		self.lambdaV1       = dataFile.readline().replace ( "\n", "" )
		self.LES            = dataFile.readline().replace ( "\n", "" )
                self.EddyType       = dataFile.readline().replace ( "\n", "" )
                self.Cs             = dataFile.readline().replace ( "\n", "" )
                self.deltaWidth     = dataFile.readline().replace ( "\n", "" )
		self.Prt            = dataFile.readline().replace ( "\n", "" )
		self.rho0           = dataFile.readline().replace ( "\n", "" )
		self.rho1           = dataFile.readline().replace ( "\n", "" )
		self.Cv0            = dataFile.readline().replace ( "\n", "" )
		self.Cv1            = dataFile.readline().replace ( "\n", "" )
		self.Ck0            = dataFile.readline().replace ( "\n", "" )
		self.Ck1            = dataFile.readline().replace ( "\n", "" )
		self.A1             = dataFile.readline().replace ( "\n", "" )
		self.A2             = dataFile.readline().replace ( "\n", "" )
		self.A3             = dataFile.readline().replace ( "\n", "" )
		self.A4             = dataFile.readline().replace ( "\n", "" )
		self.A5             = dataFile.readline().replace ( "\n", "" )
		self.A6             = dataFile.readline().replace ( "\n", "" )
		self.A7             = dataFile.readline().replace ( "\n", "" )
		self.A8             = dataFile.readline().replace ( "\n", "" )
		self.A9             = dataFile.readline().replace ( "\n", "" )
		self.A10            = dataFile.readline().replace ( "\n", "" )
		self.A11            = dataFile.readline().replace ( "\n", "" )
		self.A12            = dataFile.readline().replace ( "\n", "" )
		self.A13            = dataFile.readline().replace ( "\n", "" )
		self.A14            = dataFile.readline().replace ( "\n", "" )
		self.A15            = dataFile.readline().replace ( "\n", "" )
		self.A16            = dataFile.readline().replace ( "\n", "" )
		self.A17            = dataFile.readline().replace ( "\n", "" )
		self.A18            = dataFile.readline().replace ( "\n", "" )
		self.A19            = dataFile.readline().replace ( "\n", "" )
		self.A20            = dataFile.readline().replace ( "\n", "" )
		self.UStabilize     = dataFile.readline().replace ( "\n", "" )
		self.UStabType      = dataFile.readline().replace ( "\n", "" )
		self.TStabilize     = dataFile.readline().replace ( "\n", "" )
		self.TStabType      = dataFile.readline().replace ( "\n", "" )
		self.FStabilize     = dataFile.readline().replace ( "\n", "" )
		self.FStabType      = dataFile.readline().replace ( "\n", "" )
		self.PStabilize     = dataFile.readline().replace ( "\n", "" )
		self.PStabType      = dataFile.readline().replace ( "\n", "" )
		self.solver         = dataFile.readline().replace ( "\n", "" )
		self.krylov         = dataFile.readline().replace ( "\n", "" )
		self.pkrylov        = dataFile.readline().replace ( "\n", "" )
		self.LPrecond       = dataFile.readline().replace ( "\n", "" )
		self.LPType         = dataFile.readline().replace ( "\n", "" )
		self.RPrecond       = dataFile.readline().replace ( "\n", "" )
		self.RPType         = dataFile.readline().replace ( "\n", "" )
		self.Reordering     = dataFile.readline().replace ( "\n", "" )
		self.Maxfil         = dataFile.readline().replace ( "\n", "" )
		self.atol           = dataFile.readline().replace ( "\n", "" )
		self.rtol           = dataFile.readline().replace ( "\n", "" )
		self.maxTol         = dataFile.readline().replace ( "\n", "" )
		self.maxPicard      = dataFile.readline().replace ( "\n", "" )
		self.maxNewton      = dataFile.readline().replace ( "\n", "" )
		self.duTol          = dataFile.readline().replace ( "\n", "" )
		self.resTol         = dataFile.readline().replace ( "\n", "" )
		self.du             = dataFile.readline().replace ( "\n", "" )
		self.precdeg        = dataFile.readline().replace ( "\n", "" )		
		self.TimeScheme     = dataFile.readline().replace ( "\n", "" )
		self.order          = dataFile.readline().replace ( "\n", "" )
		self.adapt          = dataFile.readline().replace ( "\n", "" )
		self.dtRestart      = dataFile.readline().replace ( "\n", "" )
		self.dt             = dataFile.readline().replace ( "\n", "" )
		self.ratio0         = dataFile.readline().replace ( "\n", "" )
		self.dtRtol         = dataFile.readline().replace ( "\n", "" )
		self.dtAtol         = dataFile.readline().replace ( "\n", "" )
		self.nbTimeStep     = dataFile.readline().replace ( "\n", "" )
                self.PrintViscosity = dataFile.readline().replace ( "\n", "" )
		self.PrintDensity   = dataFile.readline().replace ( "\n", "" )
		self.PrintViscTurb  = dataFile.readline().replace ( "\n", "" )
		self.PrintCkCoeff   = dataFile.readline().replace ( "\n", "" )
		self.PrintCvCoeff   = dataFile.readline().replace ( "\n", "" )
		self.PrintaTCoeff   = dataFile.readline().replace ( "\n", "" )
		self.PrintCurvature = dataFile.readline().replace ( "\n", "" )
		self.PrintCapForce  = dataFile.readline().replace ( "\n", "" )
		self.PrintVorticity = dataFile.readline().replace ( "\n", "" )
		self.PrintGammaU    = dataFile.readline().replace ( "\n", "" )
		self.PrintDivU      = dataFile.readline().replace ( "\n", "" )
		self.PrintCPHull    = dataFile.readline().replace ( "\n", "" )
		self.DG             = dataFile.readline().replace ( "\n", "" )
		self.SlopeLimiter   = dataFile.readline().replace ( "\n", "" )		
		self.SLType         = dataFile.readline().replace ( "\n", "" )
		self.loicomportement= dataFile.readline().replace ( "\n", "" )
		self.LCMType        = dataFile.readline().replace ( "\n", "" )
		self.LCFType        = dataFile.readline().replace ( "\n", "" )
		self.LCSlopeLimiter = dataFile.readline().replace ( "\n", "" )		
		self.LCSLType       = dataFile.readline().replace ( "\n", "" )
		self.alphaV0        = dataFile.readline().replace ( "\n", "" )
		self.alphaV1        = dataFile.readline().replace ( "\n", "" )
		self.A21            = dataFile.readline().replace ( "\n", "" )
		self.A22            = dataFile.readline().replace ( "\n", "" )	
		self.duTolDG        = dataFile.readline().replace ( "\n", "" )
		self.resTolDG       = dataFile.readline().replace ( "\n", "" )
		self.maxIterDG      = dataFile.readline().replace ( "\n", "" )
		dataFile.close()
		
		self.elType_buttons       = []
		self.problem_buttons      = []
                self.pression_buttons     = []
		self.thermic_buttons      = []
		self.unsteady_buttons     = []
		self.multiphase_buttons   = []
                self.RecType_buttons      = []
		self.TimeScheme_buttons   = []
		self.order_buttons        = []
		self.viscType0_buttons    = []
		self.viscType1_buttons    = []
		self.deltaType_buttons    = []
		self.EddyType_buttons     = []
		self.UStabilize_buttons   = []
		self.UStabType_buttons    = []
		self.TStabilize_buttons   = []
		self.TStabType_buttons    = []
		self.FStabilize_buttons   = []
		self.FStabType_buttons    = []
		self.PStabilize_buttons   = []
		self.PStabType_buttons    = []
		self.solver_buttons       = []
		self.LPrecond_buttons     = []
		self.LPType_buttons       = []
		self.RPrecond_buttons     = []
		self.RPType_buttons       = []
		self.Reordering_buttons   = []
		self.DG_buttons			  = []
		self.SlopeLimiter_buttons	  = []
		self.SLType_buttons  = []
		self.loicomportement_buttons   = []
		self.LCMType_buttons           = []
		self.LCFType_buttons           = []
		self.LCSlopeLimiter_buttons	  = []
		self.LCSLType_buttons  = []

# IMPRESSION DU FICHIER DATA
	def printDataFile(self):
		if(self.dataFilename == ''):
			self.dataFilename = 'default'
			
		dataFile = open(self.dataFilename+'.data', "w")
		dataFile.write(self.equations+'\n')
		dataFile.write(self.elType.strip().upper()+'\n')
		dataFile.write(self.problem.strip().upper()+'\n')
		dataFile.write(self.thermic.strip()+'\n')
		dataFile.write(self.unsteady.strip()+'\n')
		dataFile.write(self.multiphase.strip()+'\n')
                dataFile.write(self.LEVEL.strip()+'\n')
                dataFile.write(self.epsilon.strip()+'\n')
		dataFile.write(self.FDIFFTOL.strip()+'\n')
		dataFile.write(self.epsP.strip()+'\n')
		dataFile.write(self.epsL.strip()+'\n')
                dataFile.write(self.Gravity.strip()+'\n')
                dataFile.write(self.Centrifugal.strip()+'\n')
                dataFile.write(self.Coriolis.strip()+'\n')
                dataFile.write(self.SurfTens.strip()+'\n')
                dataFile.write(self.ViscDiss.strip()+'\n')               
                dataFile.write(self.gamma.strip()+'\n')
                dataFile.write(self.RecType.strip().upper()+'\n')
		dataFile.write(self.viscType0.strip().upper()+'\n')
		dataFile.write(self.nu0.strip()+'\n')
		dataFile.write(self.eta0.strip()+'\n')
		dataFile.write(self.CYm0.strip()+'\n')
		dataFile.write(self.CYn0.strip()+'\n')
		dataFile.write(self.lambda0.strip()+'\n')
		dataFile.write(self.etaV0.strip()+'\n')
		dataFile.write(self.epsV0.strip()+'\n')
		dataFile.write(self.lambdaV0.strip()+'\n')
		dataFile.write(self.viscType1.strip().upper()+'\n')
		dataFile.write(self.nu1.strip()+'\n')
		dataFile.write(self.eta1.strip()+'\n')
		dataFile.write(self.CYm1.strip()+'\n')
		dataFile.write(self.CYn1.strip()+'\n')
		dataFile.write(self.lambda1.strip()+'\n')
		dataFile.write(self.etaV1.strip()+'\n')
		dataFile.write(self.epsV1.strip()+'\n')
		dataFile.write(self.lambdaV1.strip()+'\n')		
                dataFile.write(self.LES.strip()+'\n')
                dataFile.write(self.EddyType.strip()+'\n')
		dataFile.write(self.Cs.strip()+'\n')
		dataFile.write(self.deltaWidth.strip()+'\n')
		dataFile.write(self.Prt.strip()+'\n')
		dataFile.write(self.rho0.strip()+'\n')
		dataFile.write(self.rho1.strip()+'\n')
		dataFile.write(self.Cv0.strip()+'\n')
		dataFile.write(self.Cv1.strip()+'\n')
		dataFile.write(self.Ck0.strip()+'\n')
		dataFile.write(self.Ck1.strip()+'\n')
		dataFile.write(self.A1.strip()+'\n')
		dataFile.write(self.A2.strip()+'\n')
		dataFile.write(self.A3.strip()+'\n')
		dataFile.write(self.A4.strip()+'\n') 
		dataFile.write(self.A5.strip()+'\n') 
		dataFile.write(self.A6.strip()+'\n')
		dataFile.write(self.A7.strip()+'\n')
		dataFile.write(self.A8.strip()+'\n')
		dataFile.write(self.A9.strip()+'\n')
		dataFile.write(self.A10.strip()+'\n')
		dataFile.write(self.A11.strip()+'\n')
		dataFile.write(self.A12.strip()+'\n')
		dataFile.write(self.A13.strip()+'\n')
		dataFile.write(self.A14.strip()+'\n')
		dataFile.write(self.A15.strip()+'\n')
		dataFile.write(self.A16.strip()+'\n')
		dataFile.write(self.A17.strip()+'\n')
		dataFile.write(self.A18.strip()+'\n')
		dataFile.write(self.A19.strip()+'\n')
		dataFile.write(self.A20.strip()+'\n')
		dataFile.write(self.UStabilize.strip()+'\n')
		dataFile.write(self.UStabType.strip().upper()+'\n')
		dataFile.write(self.TStabilize.strip()+'\n')
		dataFile.write(self.TStabType.strip().upper()+'\n')
		dataFile.write(self.FStabilize.strip()+'\n')
		dataFile.write(self.FStabType.strip().upper()+'\n')
		dataFile.write(self.PStabilize.strip()+'\n')
		dataFile.write(self.PStabType.strip().upper()+'\n')
		dataFile.write(self.solver.strip()+'\n')
		dataFile.write(self.krylov.strip()+'\n')
		dataFile.write(self.pkrylov.strip()+'\n')
		dataFile.write(self.LPrecond+'\n')
		dataFile.write(self.LPType.strip().upper()+'\n')
		dataFile.write(self.RPrecond.strip()+'\n')
		dataFile.write(self.RPType.strip().upper()+'\n')
		dataFile.write(self.Reordering.strip()+'\n')
		dataFile.write(self.Maxfil.strip()+'\n')
		dataFile.write(self.atol.strip()+'\n')
		dataFile.write(self.rtol.strip()+'\n')
		dataFile.write(self.maxTol.strip()+'\n')
		dataFile.write(self.maxPicard.strip()+'\n')
		dataFile.write(self.maxNewton.strip()+'\n')
		dataFile.write(self.duTol.strip()+'\n')
		dataFile.write(self.resTol.strip()+'\n')
		dataFile.write(self.du.strip()+'\n')
		dataFile.write(self.precdeg.strip()+'\n')		
		dataFile.write(self.TimeScheme.strip().upper()+'\n')
		dataFile.write(self.order.strip().upper()+'\n')
		dataFile.write(self.adapt.strip()+'\n')
		dataFile.write(self.dtRestart.strip()+'\n')
		dataFile.write(self.dt.strip()+'\n')
		dataFile.write(self.ratio0.strip()+'\n')
		dataFile.write(self.dtRtol.strip()+'\n')
		dataFile.write(self.dtAtol.strip()+'\n')
		dataFile.write(self.nbTimeStep.strip()+'\n')
                dataFile.write(self.PrintViscosity.strip().upper()+'\n') 
		dataFile.write(self.PrintDensity.strip().upper()+'\n')  
		dataFile.write(self.PrintViscTurb.strip().upper()+'\n')  
		dataFile.write(self.PrintCkCoeff.strip().upper()+'\n')  
		dataFile.write(self.PrintCvCoeff.strip().upper()+'\n')   
		dataFile.write(self.PrintaTCoeff.strip().upper()+'\n')   
		dataFile.write(self.PrintCurvature.strip().upper()+'\n') 
		dataFile.write(self.PrintCapForce.strip().upper()+'\n')  
		dataFile.write(self.PrintVorticity.strip().upper()+'\n')
		dataFile.write(self.PrintGammaU.strip().upper()+'\n')    
		dataFile.write(self.PrintDivU.strip().upper()+'\n')  
		dataFile.write(self.PrintCPHull.strip().upper()+'\n') 
		dataFile.write(self.DG.strip()+'\n')
		dataFile.write(self.SlopeLimiter.strip()+'\n')	
		dataFile.write(self.SLType.strip()+'\n')
		dataFile.write(self.loicomportement.strip()+'\n')
		dataFile.write(self.LCMType.strip()+'\n')
		dataFile.write(self.LCFType.strip()+'\n')
		dataFile.write(self.LCSlopeLimiter.strip()+'\n')	
		dataFile.write(self.LCSLType.strip()+'\n')
		dataFile.write(self.alphaV0.strip()+'\n')
		dataFile.write(self.alphaV1.strip()+'\n')
		dataFile.write(self.A21.strip()+'\n')
		dataFile.write(self.A22.strip()+'\n')
		dataFile.write(self.duTolDG.strip()+'\n')
		dataFile.write(self.resTolDG.strip()+'\n')
		dataFile.write(self.maxIterDG.strip()+'\n')
		dataFile.write('END\n')
		dataFile.close()
			
# IMPRESSION D'UN FICHIER DATA AVEC LES OPTIONS PAR DEFAUT
	def printDefault(self):
		self.initDataFile()
		self.printDataFile()
		
# CHOIX DU TYPE D'ELEMENT
	def elType_Option(self):
		ELTYPE = []
		
		elTypeTitle=urwid.Text( [('subtitle',"TYPE D'ELEMENT (U-P-F-T-Tau)")])
		
		elType1 = self.create_radio_button(ELTYPE, 'P1B-P1-P1-P1', self.elType=='P1B-P1-P1-P1', self.set_elType_event)
		self.elType_buttons.append( elType1 )
                
                elType2 = self.create_radio_button(ELTYPE, 'H2-P1-P1-P1', self.elType=='H2-P1-P1-P1', self.set_elType_event)
                self.elType_buttons.append( elType2 )
		
		elType3 = self.create_radio_button(ELTYPE, 'P2-P1-P1-P1-P1', self.elType=='P2-P1-P1-P1-P1', self.set_elType_event)
		self.elType_buttons.append( elType3 )
		
		elType4 = self.create_radio_button(ELTYPE, 'P2-P1-P2-P1-P1', self.elType=='P2-P1-P2-P1-P1', self.set_elType_event)
		self.elType_buttons.append( elType4 )
		
		elType5 = self.create_radio_button(ELTYPE, 'H2-P1-H2-P1', self.elType=='H2-P1-H2-P1', self.set_elType_event)
		self.elType_buttons.append( elType5 )
		
		elType6 = self.create_radio_button(ELTYPE, 'P1P-P0-P1-P1', self.elType=='P1P-P0-P1-P1', self.set_elType_event)
		self.elType_buttons.append( elType6 )
		
		elType7  = self.create_radio_button(ELTYPE, 'P2P-P1-P1-P1-P2', self.elType=='P2P-P1-P1-P1-P2', self.set_elType_event)
		self.elType_buttons.append( elType7 )

		elType8 = self.create_radio_button(ELTYPE, 'H2-P1-P2-P1', self.elType=='H2-P1-P2-P1', self.set_elType_event)
                self.elType_buttons.append( elType8 )
		
		elType9 = self.create_radio_button(ELTYPE, 'P2-P1-P2-P1-P1', self.elType=='P2-P1-P2-P1-P1', self.set_elType_event)
		self.elType_buttons.append( elType9 )
		
		elType10  = self.create_radio_button(ELTYPE, 'P2P-P1-P2-P1-P2', self.elType=='P2P-P1-P2-P1-P2', self.set_elType_event)
		self.elType_buttons.append( elType10 )
		
		pile1 = urwid.Pile([elTypeTitle, elType1, elType2, elType3],focus_item=1)
		pile2 = urwid.Pile([BlankTitle, elType4, elType5])
		pile3 = urwid.Pile([BlankTitle, elType6, elType7, elType8,])
		pile4 = urwid.Pile([BlankTitle, elType9, elType10])

		
		#elType = urwid.Columns([pile1, pile3, Blank],0, focus_column=0)
		elType = urwid.Columns([pile1, pile3, pile4],0, focus_column=0)
		
		return elType
		
# CHOIX DU PROBLEME 
	def problem_Option(self):
		PROBLEM     = []
		USTABILIZE  = []
		USTABTYPE   = []
                PSTABILIZE  = []
                PSTABTYPE   = []
		
		problemTitle=urwid.Text( [('important',"[X] EQUATIONS DU MOUVEMENT")])
		problemS = self.create_radio_button(PROBLEM, 'STOKES', self.problem=='STOKES', self.set_problem_event)
		self.problem_buttons.append( problemS )
		
		problemNS = self.create_radio_button(PROBLEM, 'NAVIER-STOKES', self.problem=='NAVIER-STOKES', 
		self.set_problem_event)
		self.problem_buttons.append( problemNS )
		
		Ustabilize=urwid.CheckBox("STABILISATION", self.UStabilize.upper()=='.TRUE.', False,
		on_state_change=self.set_UStabilize_event)
		#stabilize=urwid.Text( [('disabled',"[ ] STABILISATION (a venir)")])
		Ustabilize=urwid.AttrWrap(Ustabilize, 'important', 'important')
		
		UstabType1 = self.create_radio_button(USTABTYPE, 'SUPG', self.UStabType.upper()=='SUPG', self.set_UStabType_event)
		#stabType1 = self.create_disabled_radio_button('SUPG')
		self.problem_buttons.append( UstabType1 )
		
		UstabType2 = self.create_radio_button(USTABTYPE, 'DW', self.UStabType.upper()=='DW', self.set_UStabType_event)
		#stabType2 = self.create_disabled_radio_button('DW')
		self.problem_buttons.append( UstabType2 )
		
		UstabType3 = self.create_radio_button(USTABTYPE, 'GLS', self.UStabType.upper()=='GLS', self.set_UStabType_event)
		#stabType3 = self.create_disabled_radio_button('GLS')
		self.problem_buttons.append( UstabType3 )
                		
		pile1   = urwid.Pile([problemTitle, problemS, problemNS], focus_item=1)
		pile2   = urwid.Pile([Ustabilize, UstabType1], focus_item=0)

		problem = urwid.Columns([pile1, pile2, Blank], 0, focus_column=0)
		
		return problem
	
# ACTIVATION ET STABILISATION DE L'EQUATION D'ENERGIE
	def thermic_Option(self):
		THERMIC     = []
		TSTABILIZE  = []
		TSTABTYPE   = []
		
		thermic=urwid.CheckBox("EQUATION D'ENERGIE", self.thermic.upper()=='.TRUE.', False,
		on_state_change=self.set_thermic_event)
		thermic=urwid.AttrWrap(thermic, 'important', 'important')
		
		stabilize=urwid.CheckBox("STABILISATION", self.TStabilize.upper()=='.TRUE.', False,
		on_state_change=self.set_TStabilize_event)
		stabilize=urwid.AttrWrap(stabilize, 'important', 'important')
		
		stabType = self.create_radio_button(TSTABTYPE, 'SUPG', True, self.set_TStabType_event)
		self.thermic_buttons.append( stabType )
				
		pile1 = urwid.Pile([thermic], focus_item=0)
		pile2 = urwid.Pile([stabilize, stabType],focus_item=0)
		
		thermic = urwid.Columns([pile1, pile2, Blank], 0, focus_column=0)
		return thermic
	
# ACTIVATION ET STABILISATION DE L'EQUATION DE TRANSPORT
	def multiphase_Option(self):
		FSTABTYPE   = []
		FLUXTYPE 	= []
		SLTYPE = []
		
		multiphase=urwid.CheckBox("EQUATION DE TRANSPORT", self.multiphase.upper()=='.TRUE.', False,
		on_state_change=self.set_multiphase_event)
		multiphase=urwid.AttrWrap(multiphase, 'important', 'important')
		
		stabilize=urwid.CheckBox("STABILISATION", self.FStabilize.upper()=='.TRUE.', False,
		on_state_change=self.set_FStabilize_event)
		stabilize=urwid.AttrWrap(stabilize, 'important', 'important')
	
		stabType = self.create_radio_button(FSTABTYPE, 'SUPG', True, self.set_FStabType_event)
		self.multiphase_buttons.append( stabType )
		discontinuousGalerkin=urwid.CheckBox("DG",self.DG.upper()=='.TRUE.', False, 
		on_state_change=self.set_DG_event)
		discontinuousGalerkin=urwid.AttrWrap(discontinuousGalerkin, 'important', 'important')

        #FluxTypeTitle=urwid.Text( [('important',"Type de flux numerique")])

		slopeLimiter1=urwid.CheckBox("SLOPE LIMITER",self.SlopeLimiter.upper()=='.TRUE.', False, 
		on_state_change=self.set_SlopeLimiter_event)
		slopeLimiter1=urwid.AttrWrap(slopeLimiter1, 'important', 'important')

		sl1 = self.create_radio_button(SLTYPE, 'SL1', self.SLType.upper()=='SL1',
		self.set_SLType_event)
		self.SLType_buttons.append( sl1 )

		sl2 = self.create_radio_button(SLTYPE, 'SL2', self.SLType.upper()=='SL2',
		self.set_SLType_event)
		self.SLType_buttons.append( sl2 )

		pile1 = urwid.Pile([multiphase], focus_item=0)
		pile2 = urwid.Pile([stabilize, stabType], focus_item=0)
		#pile3 = urwid.Pile([discontinuousGalerkin] ,focus_item=0)	
		pile3 = urwid.Pile([discontinuousGalerkin, slopeLimiter1, sl1, sl2] ,focus_item=0)		
		multiphase = urwid.Columns([pile1, pile2, pile3], 0, focus_column=0)				
		return multiphase

# LOI DE COMPORTEMENT
	def loicomportement_Option(self):
		MODELETYPE = []
		FTYPE = []
		SLOPELIMITER 	= []
		SLTYPE = []

		loicomportement=urwid.CheckBox("LOI DE COMPORTEMENT", self.loicomportement.upper()=='.TRUE.', False,
		on_state_change=self.set_loicomportement_event)
		loicomportement=urwid.AttrWrap(loicomportement, 'important', 'important')
		
		mc1 = self.create_radio_button(MODELETYPE, 'MAXWELL', self.LCMType.upper()=='MAXWELL',
		self.set_LCMType_event)
		self.LCMType_buttons.append( mc1 )

		mc2 = self.create_radio_button(MODELETYPE, 'OLDROYD-B', self.LCMType.upper()=='OLDROYD-B',
		self.set_LCMType_event)
		self.LCMType_buttons.append( mc2 )
		
		mc3 = self.create_radio_button(MODELETYPE, 'PHAN-THIEN-TANNER', self.LCMType.upper()=='PHAN-THIEN-TANNER',
		self.set_LCMType_event)
		self.LCMType_buttons.append( mc3 )
		
		mc4 = self.create_radio_button(MODELETYPE, 'GEISEKUS', self.LCMType.upper()=='GEISEKUS',
		self.set_LCMType_event)
		self.LCMType_buttons.append( mc4 )
		
		FormTypeTitle=urwid.Text( [('important',"FORME DVESS")])
		
		fm1 = self.create_radio_button(FTYPE, 'CONSTITUTIVE', self.LCFType.upper()=='CONSTITUTIVE',
		self.set_LCFType_event)
		self.LCFType_buttons.append( fm1 )

		fm2 = self.create_radio_button(FTYPE, 'LOG-CONFORMATION', self.LCFType.upper()=='LOG-CONFORMATION',
		self.set_LCFType_event)
		self.LCFType_buttons.append( fm2 )
		
		slopeLimiter=urwid.CheckBox("SLOPE LIMITER",self.LCSlopeLimiter.upper()=='.TRUE.', False, 
		on_state_change=self.set_LCSlopeLimiter_event)
		slopeLimiter=urwid.AttrWrap(slopeLimiter, 'important', 'important')

		sl1 = self.create_radio_button(SLTYPE, 'SL1', self.LCSLType.upper()=='SL1',
		self.set_LCSLType_event)
		self.LCSLType_buttons.append( sl1 )

		sl2 = self.create_radio_button(SLTYPE, 'SL2', self.LCSLType.upper()=='SL2',
		self.set_LCSLType_event)
		self.LCSLType_buttons.append( sl2 )		

		pile1 = urwid.Pile([loicomportement, mc1, mc2, mc3, mc4] ,focus_item=0)	
		pile2 = urwid.Pile([slopeLimiter, sl1, sl2] ,focus_item=0)	
		pile3 = urwid.Pile([FormTypeTitle, fm1, fm2], focus_item=1)
		loicomportement = urwid.Columns([pile1, pile3, pile2], 0, focus_column=0)		
		return loicomportement

# LISTE DES FORCES ACTIVABLES
	def force_Option(self):
		Gravity=urwid.CheckBox("FORCE GRAVITATIONNELLE", self.Gravity.upper()=='.TRUE.', False,
		on_state_change=self.set_Gravity_event)
		Gravity=urwid.AttrWrap(Gravity, 'important', 'important')
		
		Coriolis=urwid.CheckBox("FORCE DE CORIOLIS", self.Coriolis.upper()=='.TRUE.', False,
		on_state_change=self.set_Coriolis_event)
		Coriolis=urwid.AttrWrap(Coriolis, 'important', 'important')
		
		Centrifugal=urwid.CheckBox("FORCE CENTRIFUGE", self.Centrifugal.upper()=='.TRUE.', False,
		on_state_change=self.set_Centrifugal_event)
		Centrifugal=urwid.AttrWrap(Centrifugal, 'important', 'important')
		
		ViscDiss=urwid.CheckBox("DISSIPATION VISQUEUSE", self.ViscDiss.upper()=='.TRUE.', False,
		on_state_change=self.set_ViscDiss_event)
		ViscDiss=urwid.AttrWrap(ViscDiss, 'important', 'important')
		
		SurfTens=urwid.CheckBox("FORCE CAPILLAIRE", self.SurfTens.upper()=='.TRUE.', False,
                on_state_change=self.set_SurfTens_event)
                SurfTens=urwid.AttrWrap(SurfTens, 'important', 'important')
                
                #pile = urwid.Pile([Gravity, BlankTitle, Centrifugal, BlankTitle, Coriolis, BlankTitle, SurfTens, BlankTitle, ViscDiss], focus_item=0)
                pile = urwid.Pile([Gravity, Centrifugal, Coriolis, SurfTens, ViscDiss], focus_item=0)
                force = urwid.Columns([pile, Blank, Blank], 0, focus_column=0)
                
                return force
                
	
# ACTIVATION DE L'INTEGRATION EN TEMPS ET CHOIS DES SCHEMAS
	def unsteady_Option(self):
		UNSTEADY     = []
		TIMESCHEME = []
		BDFOPTION = []
		
		unsteady=urwid.CheckBox("ECOULEMENT TRANSITOIRE", self.unsteady.upper()=='.TRUE.', False,
		on_state_change=self.set_unsteady_event)
		unsteady=urwid.AttrWrap(unsteady, 'important', 'important')
		
		dt         = self.create_edit("dt         : ", self.dt, self.edit_dt_event)
		ratio0     = self.create_edit("ratio0     : ", self.ratio0, self.edit_ratio0_event)
		dtRtol     = self.create_edit("dtRtol     : ", self.dtRtol, self.edit_dtRtol_event)
		dtAtol     = self.create_edit("dtAtol     : ", self.dtAtol, self.edit_dtAtol_event)
		nbTimeStep = self.create_edit("nbTimeStep : ", self.nbTimeStep, self.edit_nbTimeStep_event)
		
		TimeSchemeTitle=urwid.Text( [('important',"SCHEMA")])
		
		TimeScheme1 = self.create_radio_button(TIMESCHEME, 'BDF', self.TimeScheme.upper()=='BDF',
		self.set_TimeScheme_event)
		self.TimeScheme_buttons.append( TimeScheme1 )
		
		OptionTitle=urwid.Text( [('important',"OPTIONS DU SCHEMA")])
		
		order = self.create_edit("Ordre (1 a 6) : ", self.order, self.edit_order_event)
		
		standard = self.create_radio_button(BDFOPTION, 'Standard', self.adapt.upper()=='.FALSE.' and self.dtRestart.upper()=='.FALSE.', self.set_bdfoption_event)
		self.unsteady_buttons.append( standard )
		
		adapt = self.create_radio_button(BDFOPTION, 'Adaptatif', self.adapt.upper()=='.TRUE.' and self.dtRestart.upper()=='.FALSE.', self.set_bdfoption_event)
		self.unsteady_buttons.append( adapt )
		
		dtRestart = self.create_radio_button(BDFOPTION, 'Adaptatif avec redemarrage', self.dtRestart.upper()=='.TRUE.' and self.dtRestart.upper()=='.TRUE.', self.set_bdfoption_event)
		self.unsteady_buttons.append( adapt )
		
		pile1 = urwid.Pile([unsteady,dt,ratio0,dtRtol,dtAtol,nbTimeStep], focus_item=0)
		pile2 = urwid.Pile([TimeSchemeTitle, TimeScheme1], focus_item=1)
		pile3 = urwid.Pile([OptionTitle, order, standard, adapt, dtRestart], focus_item=1)

		unsteady = urwid.Columns([pile1, pile2, pile3], 0, focus_column=0)
		
		return unsteady
	
	
# EDITION DES PROPRIETES PHYSIQUES DES FLUIDES ET PARAMETRE POUR LA DERIVATION ET L'INTEGRATION NUMERIQUE
	def problemData_Option(self):
		VISCTYPE0 = []
		VISCTYPE1 = []
		SURFTENS    = []
                
		Density   = urwid.Text( [('important',"Densite")])
		Viscosity = urwid.Text( [('important',"Type de viscosite")])
		parameter = urwid.Text( [('important',"Parametres")])
                
		viscType01 = self.create_radio_button(VISCTYPE0, 'CONSTANT', self.viscType0=='CONSTANT', 
		self.set_viscType0_event)
		self.viscType0_buttons.append( viscType01 )
		
		viscType02 = self.create_radio_button(VISCTYPE0, 'POWER_LAW', self.viscType0=='POWER_LAW', 
		self.set_viscType0_event)
		self.viscType0_buttons.append( viscType02 )
		
		viscType03 = self.create_radio_button(VISCTYPE0, 'CARREAU-YASUDA', self.viscType0=='CARREAU-YASUDA', self.set_viscType0_event)
		self.viscType0_buttons.append( viscType03 )
                
                
		fluid1Title = urwid.Text( [('important',"FLUIDE 1 (F=0): ")])
		nu0     = self.create_edit("mu0     : ", self.nu0, self.edit_nu0_event)
		rho0    = self.create_edit("rho0    : ", self.rho0, self.edit_rho0_event)
		Cv0     = self.create_edit("Cv0     : ", self.Cv0, self.edit_Cv0_event)
		Ck0     = self.create_edit("Ck0     : ", self.Ck0, self.edit_Ck0_event)
		eta0    = self.create_edit("eta0    : ", self.eta0, self.edit_eta0_event)
		CYm0    = self.create_edit("CYm0    : ", self.CYm0, self.edit_CYm0_event)
		CYn0    = self.create_edit("CYn0    : ", self.CYn0, self.edit_CYn0_event)
		lambda0 = self.create_edit("lambda0 : ", self.lambda0, self.edit_lambda0_event)
		etaV0   = self.create_edit("etaV0   : ", self.etaV0, self.edit_etaV0_event)
		epsV0   = self.create_edit("epsV0   : ", self.epsV0, self.edit_epsV0_event)
		lambdaV0= self.create_edit("lambdaV0: ", self.lambdaV0, self.edit_lambdaV0_event)
		alphaV0 = self.create_edit("alphaV0 : ", self.alphaV0, self.edit_alphaV0_event)
				
		viscType11 = self.create_radio_button(VISCTYPE1, 'CONSTANT', self.viscType1=='CONSTANT', 
		self.set_viscType1_event)
		self.viscType1_buttons.append( viscType11 )
		
		viscType12 = self.create_radio_button(VISCTYPE1, 'POWER_LAW', self.viscType1=='POWER_LAW', 
		self.set_viscType1_event)
		self.viscType1_buttons.append( viscType12 )
		
		viscType13 = self.create_radio_button(VISCTYPE1, 'CARREAU-YASUDA', self.viscType1=='CARREAU-YASUDA', self.set_viscType1_event)
		self.viscType1_buttons.append( viscType13 )
	        
                		
		fluid2Title = urwid.Text( [('important',"FLUIDE 2 (F=1): ")])
		nu1     = self.create_edit("mu1     : ", self.nu1, self.edit_nu1_event)
		rho1    = self.create_edit("rho1    : ", self.rho1, self.edit_rho1_event)
		Cv1     = self.create_edit("Cv1     : ", self.Cv1, self.edit_Cv1_event)
		Ck1     = self.create_edit("Ck1     : ", self.Ck1, self.edit_Ck1_event)
		eta1    = self.create_edit("eta1    : ", self.eta1, self.edit_eta1_event)
		CYm1    = self.create_edit("CYm1    : ", self.CYm1, self.edit_CYm1_event)
		CYn1    = self.create_edit("CYn1    : ", self.CYn1, self.edit_CYn1_event)
		lambda1 = self.create_edit("lambda1 : ", self.lambda1, self.edit_lambda1_event)
		etaV1   = self.create_edit("etaV1   : ", self.etaV1, self.edit_etaV1_event)
		epsV1   = self.create_edit("epsV1   : ", self.epsV1, self.edit_epsV1_event)
		lambdaV1= self.create_edit("lambdaV1: ", self.lambdaV1, self.edit_lambdaV1_event)
		alphaV1 = self.create_edit("alphaV1 : ", self.alphaV1, self.edit_alphaV1_event)
		
		
		domain     = urwid.Text( [('important',"DOMAINE ENTIER")])
		LEStext    = urwid.Text( [('important',"Parametres L.E.S.")])
		Cs         = self.create_edit("Cs     : ", self.Cs, self.edit_Cs_event)
                deltaWidth = self.create_edit("delta  : ", self.deltaWidth, self.edit_deltaWidth_event)
		Prt        = self.create_edit("Prt    : ", self.Prt, self.edit_Prt_event)
		
		SurfTensTitle = urwid.Text( [('important',"Tension de surface")])
		gamma = self.create_edit("gamma  : ", self.gamma, self.edit_gamma_event)
		
		CtrlPtsTitle = urwid.Text( [('important',"Points de controle")])
		epsP = self.create_edit("epsP   : ", self.epsP, self.edit_epsP_event)
		epsL = self.create_edit("epsL   : ", self.epsL, self.edit_epsL_event)
		
		pile1 = urwid.Pile([fluid1Title, parameter, rho0, Cv0, Ck0, nu0, BlankTitle, eta0, CYm0, CYn0, 
		lambda0, BlankTitle, etaV0, epsV0, lambdaV0, alphaV0, BlankTitle, Viscosity, viscType01, viscType02, viscType03], focus_item=2)
		 
		pile2 = urwid.Pile([fluid2Title, parameter, rho1, Cv1, Ck1, nu1, BlankTitle, eta1, CYm1, CYn1, 
		lambda1, BlankTitle, etaV1, epsV1, lambdaV1, alphaV1, BlankTitle, Viscosity, viscType11, viscType12, viscType13], focus_item=2)
		
		pile3 = urwid.Pile([domain, LEStext, Cs, deltaWidth, Prt, BlankTitle, SurfTensTitle, gamma, 
		BlankTitle, CtrlPtsTitle, epsP, epsL], focus_item=2)
		
		problemData = urwid.Columns([pile1, pile2, pile3], 0, focus_column=0) 
		return problemData
	
	def F_Option(self):
		RECTYPE = []
		
		SurfCapt = urwid.Text( [('important',"CAPTURE D'INTERFACE")])
                LEVEL    = self.create_edit("LEVEL    : ", self.LEVEL, self.edit_LEVEL_event)
                epsilon  = self.create_edit("epsilon  : ", self.epsilon, self.edit_epsilon_event)
		FDIFFTOL = self.create_edit("FDIFFTOL : ", self.FDIFFTOL, self.edit_FDIFFTOL_event)
                
                RecType = urwid.Text( [('important',"RECONSTRUCTION DES DERIVEES")])
                SLF = self.create_radio_button(RECTYPE, 'SLF', self.RecType.upper()=='SLF',
                self.set_RecType_event)
                self.RecType_buttons.append( SLF )
                
                DLF = self.create_radio_button(RECTYPE, 'DLF', self.RecType.upper()=='DLF',
                self.set_RecType_event)
                self.RecType_buttons.append( DLF )
                
                QF = self.create_radio_button(RECTYPE, 'QF', self.RecType.upper()=='QF',
                self.set_RecType_event)
                self.RecType_buttons.append( QF )
		
		MR = self.create_radio_button(RECTYPE, 'MR', self.RecType.upper()=='MR',
                self.set_RecType_event)
                self.RecType_buttons.append( MR )
                
                DL2P = self.create_radio_button(RECTYPE, 'DL2P', self.RecType.upper()=='DL2P',
                self.set_RecType_event)
                self.RecType_buttons.append( DL2P )
		
		SLFTEXT  = urwid.Text( [('edit',"Simple Linear Fitting")])
                
                DLFTEXT  = urwid.Text( [('edit',"Double Linear Fitting")])
                
                QFTEXT   = urwid.Text( [('edit',"Quadratic Fitting")])
		
		MRTEXT   = urwid.Text( [('edit',"Marchandise & Remacle")])
                
                DL2PTEXT = urwid.Text( [('edit',"Double L2 Projection")])
		
		pile1 = urwid.Pile([SurfCapt, LEVEL, epsilon, FDIFFTOL], focus_item=1)
		 
		pile2 = urwid.Pile([RecType, SLF, DLF, QF, MR, DL2P], focus_item=2)
		
		pile3 = urwid.Pile([BlankTitle, SLFTEXT, DLFTEXT, QFTEXT, MRTEXT, DL2PTEXT])
		
		FData = urwid.Columns([pile1, pile2, pile3], 0, focus_column=0) 
		
		return FData
	
	def Diff_Int_Option(self):
		
		DiffTitle = urwid.Text( [('important',"DERIVATION")])
		du        = self.create_edit("du         : ", self.du, self.edit_du_event)		
		
		IntTitle = urwid.Text( [('important',"INTEGRATION")])
                PRECDEG  = self.create_edit("Degre de precision : ", self.precdeg, self.edit_precdeg_event)		
		
		pile1 = urwid.Pile([DiffTitle, du], focus_item=1)
		pile2 = urwid.Pile([IntTitle, PRECDEG], focus_item=1)
		
		DiffIntData = urwid.Columns([pile1, pile2, Blank], 0, focus_column=0) 
		return DiffIntData
        
        def turbulence_Option(self):
                EDDYTYPE = []
                DELTATYPE = []
                
                turbulence=urwid.CheckBox("TURBULENCE (L.E.S.)", self.LES.upper()=='.TRUE.', False,
                on_state_change=self.set_LES_event)
                turbulence=urwid.AttrWrap(turbulence, 'important', 'important')
                
                EddyType     = urwid.Text( [('important',"TYPE DE VISCOSITE TURBULENTE")])
                deltaType   = urwid.Text( [('important',"Type de filtre")])
                BlankTitle  = urwid.Text( [('important',"")])

                EddyType1  = self.create_radio_button(EDDYTYPE, 'SMAGORINSKY', self.EddyType=='SMAGORINSKY', 
                self.set_EddyType_event)
                self.EddyType_buttons.append(EddyType1)
                
                #EddyType2  = self.create_radio_button(EDDYTYPE, 'GERMANO', self.EddyType=='GERMANO', 
                #self.set_EddyType_event)
                #self.EddyType_buttons.append(EddyType2)
                
                #EddyType3  = self.create_radio_button(EDDYTYPE, 'PIOMELLI', self.EddyType=='PIOMELLI', 
                #self.set_EddyType_event)
                #self.EddyType_buttons.append(EddyType3)
                
                EddyType4  = self.create_radio_button(EDDYTYPE, 'WALE', self.EddyType=='WALE', 
                self.set_EddyType_event)
                self.EddyType_buttons.append(EddyType4)

                pile1 = urwid.Pile([turbulence], focus_item=0)
		pile2 = urwid.Pile([EddyType, EddyType1, EddyType4], focus_item=1)
                
                turbulenceData = urwid.Columns([pile1, pile2, Blank], 0, focus_column=0) 
                
                return turbulenceData

	
# SELECTION DU SOLVEUR LINEAIRE
	def solver_Option(self):
		SOLVER=[]
		
		direct    = urwid.Text( [('important',"METHODES DIRTECTES")])
		krylov    = urwid.Text( [('important',"METHODES DE KRYLOV")])
		projeted  = urwid.Text( [('important',"METHODES PROJETEES")])
		
		PDS = self.create_radio_button(SOLVER, 'PDS', self.solver.upper()=='PDS', self.set_solver_event)
		self.solver_buttons.append( PDS )
		
		UMF = self.create_radio_button(SOLVER, 'UMF', self.solver.upper()=='UMF', self.set_solver_event)
		self.solver_buttons.append( UMF )
				
		CG = self.create_radio_button(SOLVER, 'CG', self.solver.upper()=='CG', self.set_solver_event)
		self.solver_buttons.append( CG )
		
		MINRES = self.create_radio_button(SOLVER, 'MINRES', self.solver.upper()=='MINRES', self.set_solver_event)
		self.solver_buttons.append( MINRES )
		
		SYMMLQ = self.create_radio_button(SOLVER, 'SYMMLQ', self.solver.upper()=='SYMMLQ', self.set_solver_event)
		self.solver_buttons.append( SYMMLQ )
		
		CGNR = self.create_radio_button(SOLVER, 'CGNR', self.solver.upper()=='CGNR', self.set_solver_event)
		CGNR = urwid.AttrWrap(CGNR, 'button normal', 'button select')
		self.solver_buttons.append( CGNR )
		
		CGNE = self.create_radio_button(SOLVER, 'CGNE', self.solver.upper()=='CGNE', self.set_solver_event)
		self.solver_buttons.append( CGNE )
		
		LSQR = self.create_radio_button(SOLVER, 'LSQR', self.solver.upper()=='LSQR', self.set_solver_event)
		self.solver_buttons.append( LSQR )
		
		CGS = self.create_radio_button(SOLVER, 'CGS', self.solver.upper()=='CGS', self.set_solver_event)
		self.solver_buttons.append( CGS )
		
		BICG = self.create_radio_button(SOLVER, 'BICG', self.solver.upper()=='BICG', self.set_solver_event)
		self.solver_buttons.append( BICG )
		
		BICGSTAB = self.create_radio_button(SOLVER, 'BICGSTAB', self.solver.upper()=='BICGSTAB', 
		self.set_solver_event)
		self.solver_buttons.append( BICGSTAB )
		
		BICGSTAB2 = self.create_radio_button(SOLVER, 'BICGSTAB2', self.solver.upper()=='BICGSTAB2', 
		self.set_solver_event)
		self.solver_buttons.append( BICGSTAB2 )
		
		QMR = self.create_radio_button(SOLVER, 'QMR', self.solver.upper()=='QMR', self.set_solver_event)
		self.solver_buttons.append( QMR )
		
		TFQMR = self.create_radio_button(SOLVER, 'TFQMR', self.solver.upper()=='TFQMR', self.set_solver_event)
		self.solver_buttons.append( TFQMR )
		
		GMRES = self.create_radio_button(SOLVER, 'GMRES', self.solver.upper()=='GMRES', self.set_solver_event)
		self.solver_buttons.append( GMRES )
                
                GCR = self.create_radio_button(SOLVER, 'GCR', self.solver.upper()=='GCR', self.set_solver_event)
                self.solver_buttons.append( GCR )
		
		DYNAMIC = self.create_radio_button(SOLVER, 'DYNAMIC', self.solver.upper()=='DYNAMIC', 
		self.set_solver_event)
		self.solver_buttons.append( DYNAMIC )
		
		PLSQR = self.create_radio_button(SOLVER, 'PLSQR', self.solver.upper()=='PLSQR', self.set_solver_event)
		self.solver_buttons.append( PLSQR )
		
		PBICGSTAB = self.create_radio_button(SOLVER, 'PBICGSTAB', self.solver.upper()=='PBICGSTAB', 
		self.set_solver_event)
		self.solver_buttons.append( PBICGSTAB )
		
		PTFQMR = self.create_radio_button(SOLVER, 'PTFQMR', self.solver.upper()=='PTFQMR', self.set_solver_event)
		self.solver_buttons.append( PTFQMR )
		
		PCGS = self.create_radio_button(SOLVER, 'PCGS', self.solver.upper()=='PCGS', self.set_solver_event)
		self.solver_buttons.append( PCGS )
		
		PBICGSTAB2 = self.create_radio_button(SOLVER, 'PBICGSTAB2', self.solver.upper()=='PBICGSTAB2', 
		self.set_solver_event)
		self.solver_buttons.append( PBICGSTAB2 )
		
		PQMR = self.create_radio_button(SOLVER, 'PQMR', self.solver.upper()=='PQMR', self.set_solver_event)
		self.solver_buttons.append( PQMR )
		
		PBICG = self.create_radio_button(SOLVER, 'PBICG', self.solver.upper()=='PBICG', self.set_solver_event)
		self.solver_buttons.append(PBICG  )
		
		PCG = self.create_radio_button(SOLVER, 'PCG', self.solver.upper()=='PCG', self.set_solver_event)
		self.solver_buttons.append( PCG )
		
		PMINRES = self.create_radio_button(SOLVER, 'PMINRES', self.solver.upper()=='PMINRES', self.set_solver_event)
		self.solver_buttons.append( PMINRES )
		
		PSYMMLQ = self.create_radio_button(SOLVER, 'PSYMMLQ', self.solver.upper()=='PSYMMLQ', self.set_solver_event)
		self.solver_buttons.append( PSYMMLQ )
		
		PGCR = self.create_radio_button(SOLVER, 'PGCR', self.solver.upper()=='PGCR', self.set_solver_event)
		self.solver_buttons.append( PGCR )
		
		PGMRES = self.create_radio_button(SOLVER, 'PGMRES', self.solver.upper()=='PGMRES', self.set_solver_event)
		self.solver_buttons.append( PGMRES )
		
		if(rules.PARDISO_MKL == 1 or rules.PARDISO_PRJ == 1):
			pile1 = urwid.Pile([direct, PDS, UMF], focus_item=1)
		else:
			pile1 = urwid.Pile([direct, UMF], focus_item=1)
			
		pile2 = urwid.Pile([krylov, CG, MINRES, SYMMLQ, CGS, BICG, BICGSTAB, BICGSTAB2, QMR, TFQMR, GMRES, GCR], focus_item=1)
		pile3 = urwid.Pile([projeted, PCG, PMINRES, PSYMMLQ, PCGS, PBICG, PBICGSTAB, PBICGSTAB2, PQMR, PTFQMR, PGMRES, PGCR], focus_item=1)                      
		if(rules.PROJ_KRYLOV ==1 and rules.HSL == 1):
			solver = urwid.Columns([pile1, pile2, pile3],0, focus_column=0)
		else:
			solver = urwid.Columns([pile1, pile2, blank],0, focus_column=0)
		
		return solver
	
# ACTIVATION ET CHOIX DES PRECONDITIONNEURS ET PARAMETRE POUR LES SOLVEURS LINEAIRE/NON-LINEAIRE
	def precond_Option(self):
		RPRECOND = []
		LPRECOND = []
		ORDERING = []

		LPrecond=urwid.CheckBox("PRECONDITIONNEUR A GAUCHE", self.LPrecond.upper()=='.TRUE.', False,
		on_state_change=self.set_LPrecond_event)
		LPrecond=urwid.AttrWrap(LPrecond, 'important', 'important')
		
		RPrecond=urwid.CheckBox("PRECONDITIONNEUR A DROITE", self.RPrecond.upper()=='.TRUE.', False,
		on_state_change=self.set_RPrecond_event)
		RPrecond=urwid.AttrWrap(RPrecond, 'important', 'important')
		
		Reordering=urwid.CheckBox("REORDONNEMENT DES INDICES", self.Reordering.upper()=='.TRUE.', False,
		on_state_change=self.set_Reordering_event)
		Reordering=urwid.AttrWrap(Reordering, 'important', 'important')
		
		#LPType1 = self.create_radio_button(LPRECOND, 'ILU0', self.LPType.upper()=='ILU0', self.set_LPType_event)
		#self.LPType_buttons.append( LPType1 )
		
		#LPType2 = self.create_radio_button(LPRECOND, 'ILUT', self.LPType.upper()=='ILUT', self.set_LPType_event)
		#self.solver_buttons.append( LPType2 )
		
		LPType3 = self.create_radio_button(LPRECOND, 'ILUO', self.LPType.upper()=='ILUO', self.set_LPType_event)
		self.solver_buttons.append( LPType3 )
		
		LPType4 = self.create_radio_button(LPRECOND, 'MILUP', self.LPType.upper()=='MILUP', self.set_LPType_event)
		self.solver_buttons.append( LPType4 )
		
		#RPType1 = self.create_radio_button(RPRECOND, 'ILU0', self.RPType.upper()=='ILU0', self.set_RPType_event)
		#self.solver_buttons.append( RPType1 )
		
		#RPType2 = self.create_radio_button(RPRECOND, 'ILUT', self.RPType.upper()=='ILUT', self.set_RPType_event)
		#self.solver_buttons.append( RPType2 )
		
		RPType3 = self.create_radio_button(RPRECOND, 'ILUO', self.RPType.upper()=='ILUO', self.set_RPType_event)
		self.solver_buttons.append( RPType3 )
		
		RPType4 = self.create_radio_button(RPRECOND, 'MILUP', self.RPType.upper()=='MILUP', self.set_RPType_event)
		self.solver_buttons.append( RPType4 )
		
		pile1 = urwid.Pile([LPrecond, LPType3, LPType4], focus_item=0)
		pile2 = urwid.Pile([RPrecond, RPType3, RPType4], focus_item=0)
		pile3 = urwid.Pile([Reordering], focus_item=0)
		precondData = urwid.Columns([pile1, pile2, pile3],0, focus_column=0)
		
		return precondData
        
        def parameter_Option(self):
          
                tolerance  = urwid.Text( [('important',"Tolerances")])
                iteration  = urwid.Text( [('important',"Nombre d'iterations Picards/Newton")])
                ILUT       = urwid.Text( [('important',"Largeur de bande maximale pour ILUT et MILUP")])
                DGSOLVEUR  = urwid.Text( [('important',"DG SOLVERS")])
                tolDG      = urwid.Text( [('important',"Tolerances")])
                nbIterDG   = urwid.Text( [('important',"Nombre d'iterations")])
                
                Parameter     = urwid.Text( [('subtitle',"PARAMETRES DES SOLVERS")])
                atol          = self.create_edit("atol          : ", self.atol, self.edit_atol_event)
                rtol          = self.create_edit("rtol          : ", self.rtol, self.edit_rtol_event)
                maxTol        = self.create_edit("maxTol        : ", self.maxTol, self.edit_maxTol_event)
                duTol         = self.create_edit("duTol         : ", self.duTol, self.edit_duTol_event)
                resTol        = self.create_edit("resTol        : ", self.resTol, self.edit_resTol_event)
                Maxfil        = self.create_edit("Maxfil        : ", self.Maxfil, self.edit_Maxfil_event)
                maxPicard     = self.create_edit("maxPicard     : ", self.maxPicard, self.edit_maxPicard_event)
                maxNewton     = self.create_edit("maxNewton     : ", self.maxNewton, self.edit_maxNewton_event)
                duTolDG       = self.create_edit("duTol         : ", self.duTolDG, self.edit_duTolDG_event)
                resTolDG      = self.create_edit("resTol        : ", self.resTolDG, self.edit_resTolDG_event)
                maxIterDG     = self.create_edit("maxPicard     : ", self.maxIterDG, self.edit_maxIterDG_event)

                pile1 = urwid.Pile([Parameter, tolerance, atol, rtol, maxTol, duTol, resTol], focus_item=2)
                pile2 = urwid.Pile([BlankTitle, iteration, maxPicard, maxNewton], focus_item=2)
                pile3 = urwid.Pile([BlankTitle, ILUT, Maxfil], focus_item=2)
                pile4 = urwid.Pile([DGSOLVEUR, duTolDG, resTolDG, maxIterDG], focus_item=2)
                col1  = urwid.Columns([pile1, pile2, pile3],0, focus_column=0)
                col2  = urwid.Columns([pile4, BlankTitle, BlankTitle], 0, focus_column=0)
                parameterData = urwid.Pile([col1,BlankTitle, col2],focus_item=0)
                
                return parameterData
                
# ADIMENSIONALISATION
	def adim_Option(self):
                A1  = self.create_edit("rho dUdt          : ", self.A1, self.edit_A1_event)
                A2  = self.create_edit("rho (U grad) U    : ", self.A2, self.edit_A2_event)
                A3  = self.create_edit("mu div(grad(U))   : ", self.A3, self.edit_A3_event)
                A4  = self.create_edit("mu_t div(grad(U)) : ", self.A4, self.edit_A4_event)
                A5  = self.create_edit("grad(P) et div(U) : ", self.A5, self.edit_A5_event)
                A6  = self.create_edit("rho Cv dTdt       : ", self.A6, self.edit_A6_event)
                A7  = self.create_edit("rho Cv U grad(T)  : ", self.A7, self.edit_A7_event)
                A8  = self.create_edit("Ck div(grad(T))   : ", self.A8, self.edit_A8_event)
                A9  = self.create_edit("Ck_t div(grad(T)) : ", self.A9, self.edit_A9_event)
                A10 = self.create_edit("gravite               : ", self.A10, self.edit_A10_event)
                A11 = self.create_edit("force centrifuge      : ", self.A11, self.edit_A11_event)
                A12 = self.create_edit("force de Coriolis     : ", self.A12, self.edit_A12_event)
                A13 = self.create_edit("force capillaire      : ", self.A13, self.edit_A13_event)
                A14 = self.create_edit("dissipation visqueuse : ", self.A14, self.edit_A14_event) 
                A15 = self.create_edit("dT_ijdt                   : ", self.A15, self.edit_A15_event)
                A16 = self.create_edit("T_ij                      : ", self.A16, self.edit_A16_event)
                A17 = self.create_edit("lambda (U grad) T_ij      : ", self.A17, self.edit_A17_event)
                A18 = self.create_edit("lambda div(U) T_ij        : ", self.A18, self.edit_A18_event)
                A19 = self.create_edit("lambda T_ij grad(U)^t     : ", self.A19, self.edit_A19_event)
                A20 = self.create_edit("eta (grad(U)+grad(U)^t)   : ", self.A20, self.edit_A20_event)
                A21 = self.create_edit("(alpha lambda)/eta T_ij^2 : ", self.A21, self.edit_A21_event)
                A22 = self.create_edit("exponential PTT           : ", self.A22, self.edit_A22_event)

                
                EqMouv = urwid.Text( [('important',"EQUATIONS DU MOUVEMENT")])
                EqChal = urwid.Text( [('important',"EQUATION D'ENERGIE")])
                EqVis  = urwid.Text( [('important',"EQUATIONS VISCOELASTIQUES")])
                Forces = urwid.Text( [('important',"FORCES")])

                pile1 = urwid.Pile([EqMouv, A1, A2, A3, A4, A5], focus_item=1)
                pile2 = urwid.Pile([EqChal, A6, A7, A8, A9], focus_item=1)
                pile3 = urwid.Pile([Forces, A10, A11, A12, A13, A14], focus_item=1)
                pile4 = urwid.Pile([EqVis, A15, A16, A17, A18, A19, A20, A21, A22], focus_item=1)
                col1  = urwid.Columns([pile1, pile2,  pile3],0, focus_column=0)
                col2  = urwid.Columns([pile4, Blank, Blank],0, focus_column=0)
                
                adimCoef = urwid.Pile([col1,BlankTitle, col2],focus_item=0)
                
                return adimCoef

		
# CHOIX DU FORMAT D'IMPRESSION ET DE SORTIE
	def print_Option(self):
		
		PrintViscosity=urwid.CheckBox("mu", self.PrintViscosity.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintViscosity_event)
		PrintViscosity=urwid.AttrWrap(PrintViscosity, 'important', 'important')
		
		PrintDensity=urwid.CheckBox("rho", self.PrintDensity.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintDensity_event)
		PrintDensity=urwid.AttrWrap(PrintDensity, 'important', 'important')
		
		PrintViscTurb=urwid.CheckBox("nu_T", self.PrintViscTurb.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintViscTurb_event)
		PrintViscTurb=urwid.AttrWrap(PrintViscTurb, 'important', 'important')
		
		PrintCkCoeff=urwid.CheckBox("ck", self.PrintCkCoeff.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintCkCoeff_event)
		PrintCkCoeff=urwid.AttrWrap(PrintCkCoeff, 'important', 'important')
		
		PrintCvCoeff=urwid.CheckBox("cv", self.PrintCvCoeff.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintCvCoeff_event)
		PrintCvCoeff=urwid.AttrWrap(PrintCvCoeff, 'important', 'important')
		
		PrintaTCoeff=urwid.CheckBox("a_T", self.PrintaTCoeff.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintaTCoeff_event)
		PrintaTCoeff=urwid.AttrWrap(PrintaTCoeff, 'important', 'important')
		
		PrintCurvature=urwid.CheckBox("courbure", self.PrintCurvature.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintCurvature_event)
		PrintCurvature=urwid.AttrWrap(PrintCurvature, 'important', 'important')
		
		PrintCapForce=urwid.CheckBox("force capillaire", self.PrintCapForce.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintCapForce_event)
		PrintCapForce=urwid.AttrWrap(PrintCapForce, 'important', 'important')
		
		PrintVorticity=urwid.CheckBox("curl(U) (vorticite)", self.PrintVorticity.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintVorticity_event)
		PrintVorticity=urwid.AttrWrap(PrintVorticity, 'important', 'important')
		
		PrintGammaU=urwid.CheckBox("(grad(U)+grad(U)^T)/2", self.PrintGammaU.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintGammaU_event)
		PrintGammaU=urwid.AttrWrap(PrintGammaU, 'important', 'important')
		
		PrintDivU=urwid.CheckBox("div(U)", self.PrintDivU.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintDivU_event)
		PrintDivU=urwid.AttrWrap(PrintDivU, 'important', 'important')
		
		PrintCPHull=urwid.CheckBox("points de controle", self.PrintCPHull.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintCPHull_event)
		PrintCPHull=urwid.AttrWrap(PrintCPHull, 'important', 'important')
		
		pile1 = urwid.Pile([PrintViscosity,PrintCkCoeff,PrintCurvature,PrintGammaU],focus_item=0)
		pile2 = urwid.Pile([PrintDensity,PrintCvCoeff,PrintCapForce,PrintDivU],focus_item=0)
		pile3 = urwid.Pile([PrintViscTurb,PrintaTCoeff,PrintVorticity,PrintCPHull],focus_item=0)
		printOption = urwid.Columns([pile1, pile2, pile3], 0, focus_column=0)
		
		return printOption

		
# CONSTRICTION DE L'INTERFACE
	def setup_view(self):
		lst = []
		filename = self.create_edit(" Nom du fichier (sans extension) : ", self.dataFilename, 
		self.edit_filename_event)
		filename  = urwid.Padding( filename,'left')
		lst.append(filename)
		
		elType  = self.elType_Option()
		lst.append(urwid.Divider())
		lst.append(elType)
		
		syseq = urwid.Text("SYSTEME D'EQUATIONS", align='left')
		syseq = urwid.AttrWrap(syseq, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(syseq)
		
		problem  = self.problem_Option()
		lst.append(problem)
		
		thermic  = self.thermic_Option()
		lst.append(urwid.Divider())
		lst.append(thermic)
				
		multiphase  = self.multiphase_Option()
		lst.append(urwid.Divider())
		lst.append(multiphase)

		loicomportement  = self.loicomportement_Option()
		lst.append(urwid.Divider())
		lst.append(loicomportement)

		unsteady  = self.unsteady_Option()
		lst.append(urwid.Divider())
		lst.append(unsteady)
		
		turbulenceData = self.turbulence_Option()
                lst.append(urwid.Divider())
                lst.append(turbulenceData)
		
		sysforce = urwid.Text("FORCES", align='left')
		sysforce = urwid.AttrWrap(sysforce, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(sysforce)
		
		force = self.force_Option()
		#lst.append(urwid.Divider())
		lst.append(force)
		
		sysparam = urwid.Text("PARAMETRES DU SYSTEME D'EQUATIONS", align='left')
		sysparam = urwid.AttrWrap(sysparam, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(sysparam)
		
		problemData = self.problemData_Option()
		lst.append(problemData)
		
		sysadim = urwid.Text("COEFFICIENTS ADIMENSIONNELS", align='left')
		sysadim = urwid.AttrWrap(sysadim, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(sysadim)
		
		adimData = self.adim_Option()
		lst.append(adimData)
			
		DiffInt = urwid.Text("DIFFERENTIATION ET INTEGRATION NUMERIQUE", align='left')
		DiffInt = urwid.AttrWrap(DiffInt, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(DiffInt)
		
		DiffIntData = self.Diff_Int_Option()
		lst.append(DiffIntData)
		
		FText = urwid.Text("PSEUDO-CONCENTRATION", align='left')
		FText = urwid.AttrWrap(FText, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(FText)
		
		FData = self.F_Option()
		lst.append(FData)
		
		solverChoice = urwid.Text("SOLVERS LINEAIRE ET NON-LINEAIRE", align='left')
		solverChoice = urwid.AttrWrap(solverChoice, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(solverChoice)
		
		solver = self.solver_Option()
		lst.append(solver)
		
		precondData = self.precond_Option()
		lst.append(urwid.Divider())
		lst.append(precondData)
                
                parameterData = self.parameter_Option()
                lst.append(urwid.Divider())
                lst.append(parameterData)
		
		printOptionText = urwid.Text("OPTIONS D'IMPRESSION", align='left')
		printOptionText = urwid.AttrWrap(printOptionText, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(printOptionText)
		
		printOption = self.print_Option()
		lst.append(printOption)
			
		bdy = urwid.ListBox(urwid.SimpleListWalker(lst))
		
		# Frame
		bdy = urwid.AttrWrap(bdy, 'body')
		hdr = urwid.Text("DARYL3D", align='center')
		hdr = urwid.AttrWrap(hdr, 'header')
		ftr = urwid.Text("F5 [Sauvegarder]        F8 [Sauvegarder et Quitter]        Esc [Quitter]", align='center')
		ftr = urwid.AttrWrap(ftr, 'footer')
		bdy = urwid.Frame(header=hdr, body=bdy, footer=ftr)

		return bdy

# LE MAIN
	def main(self,filename):
		if(filename == ''):
			self.initDataFile()
		else:
			try:
				FileIn = open(filename.strip()+'.data','r')
			except:
				self.initDataFile()
				self.dataFilename = filename.strip()
			else:
				FileIn.close()
				self.loadDataFile(filename)
			
		self.ui = urwid.raw_display.Screen()
		self.ui.register_palette(self.palette)
		self.ui.set_input_timeouts(5.0)
		self.view = self.setup_view()
		self.ui.run_wrapper(self.run)
		
	
	def run(self):
		self.ui.set_mouse_tracking()
		size = self.ui.get_cols_rows()
		show_exit = False
		do_exit = False
		while True:
                        canvas = self.view.render(size, focus=True)
                        
			self.ui.draw_screen(size, canvas)
			if do_exit:
				break
				
			keys = self.ui.get_input()
				
			#if show_exit:
				#if 'y' in keys or 'Y' in keys:
					#do_exit = True
				#show_exit = False
				#continue

			self.handle_input(size, keys)
			if 'window resize' in keys:
				size = self.ui.get_cols_rows()
			if 'f5' in keys:
				self.printDataFile()
			if 'f8' in keys:
				self.printDataFile()
				return
                        elif 'esc' in keys:
                                return
	
	def handle_input(self, size, keys):
		for k in keys:
			if urwid.is_mouse_event(k):
				event, button, col, row = k
				self.view.mouse_event( size, event, 
					button, col, row, focus=True )
			elif k != 'window resize':
				self.view.keypress( size, k )

def DarylUIMain():
	nargc = 0
	args  = sys.argv[1:]
	nbArgs = len(args)
	
	if(nbArgs == 0):
		filename = ''
	elif(nbArgs == 1):
		currArg = args[0]
		currArg = currArg.split('.')
		length  = len(currArg)
		
		if(currArg[length-1] != 'data'):
			print args[0]
			print 'Format de fichier non supporte.'
			return 1
		
		filename = currArg[0]
	else:
		print "\nERREUR : Trop de parametres en entrees\n"
		return 1
	
	DarylDisplay().main(filename)
	return 0
	
if '__main__'==__name__:
	DarylUIMain()
