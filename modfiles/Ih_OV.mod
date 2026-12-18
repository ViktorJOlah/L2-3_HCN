TITLE Ih_OV

:this modfile is constructed with a -14 ljp in mind, to be consistent with the rest of the modfiles from the Allen Institute. 
:To get the measured curves, sset ljp to 0 


NEURON {
	SUFFIX Ih_OV
	NONSPECIFIC_CURRENT ihcn
	RANGE gbar, g, ihcn
	GLOBAL minf, mtau, vshiftact, tshift
}

PARAMETER {
	gbar = 0.00001 (S/cm2) 
	ehcn =  -31.0 (mV)
	q10=3
	vshiftact = 108.903
	tshift = 7.945076362202287
	ljp = -14.0 (mV)
}


UNITS {
	(mA) = (milliamp)
	(mV) = (millivolt)
	(pS) = (picosiemens)
	(um) = (micron)
} 

ASSIGNED {
	v	(mV)
	ihcn	(mA/cm2)
	g	(S/cm2)
	minf
	mtau	 	
}
 

STATE { m h}

BREAKPOINT {
        SOLVE states METHOD cnexp
	ihcn = gbar*m*(v - ehcn-ljp)
} 

INITIAL {
	trates(v)
	m=minf    
}

DERIVATIVE states {   
        trates(v)      
        m' = (minf-m)/mtau
}

PROCEDURE trates(v) { 
 
        minf = 1/(1+exp((v+vshiftact-ljp)/6.85))
		mtau = tshift + 0.5+17.018921465600066*exp(-0.5*((v+86.2822952245068-ljp)/16.203252427339123)^2)
}

