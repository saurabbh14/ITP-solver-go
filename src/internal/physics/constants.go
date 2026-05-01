package physics

const (
	AU2A  = 0.52917706
	CM2AU = 4.5554927e-6
	AU2FS = 0.024
	AU2EV = 27.2116
	Mass  = 1836.15
	ME    = 1.0
)

var (
	MReduced = 0.5 * Mass
	MEff     = (2.0 * Mass) / (2.0*Mass + 1.0)
)
