package grid

type TimeGrid struct {
	NT		int
	T0		float64
	TEnd	float64
	DT		float64
	Tgrid	[]float64
}

func NewTimeGridwithTimeStep(t0, dt float64, nt int) *TimeGrid {
	timegrid := make([]float64, nt)
	for i := 0; i < nt; i++ {
		timegrid[i] = float64(i) * dt
	}
	return &TimeGrid{
		NT:		nt,
		T0:		t0,
		DT:		dt,
		TEnd:	t0 + float64(nt) * dt,
		Tgrid:  timegrid,
	}
}