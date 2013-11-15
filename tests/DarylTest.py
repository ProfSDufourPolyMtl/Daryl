#!/usr/bin/python
# -*- coding: utf-8 -*-
import os
import sys
import time

# Compilation 
def CompileProblem(problem, equation):
	command = 'cd ' + problem + '; make ' + equation + '> ' + problem + '.out'
	os.system(command)

# Résolution
def SolveProblem(problem):
	command = 'cd ' + problem + '; nohup ./bin/Daryl.py ' + problem + '.data ' + problem + '.mesh' + '>> ' + problem + '.out'
	os.system(command)

# Comparaison
#def CompareProblemSolution():

# Programme principal
def DarylTestMain():
	problem  = ['poisplan', 'poisplanflux', 'poisplanheat', 'pois2fluidsDGP1', 'pois2fluidsDGP2' , 'ampere'  ,'ampereflux' ]
	equation = ['stokes'  , 'stokes'      , 'stokes'      , 'stokes'         , 'stokes'          , 'maxwell' , 'maxwell'] 
	
	for i in range(len(problem)):
		CompileProblem(problem[i], equation[i])
		SolveProblem(problem[i])
		
		command = 'cd ' + problem[i] + '; make purge; rm Daryl.*'
		os.system(command)
	return 0

# On lance le tout
DarylTestMain()