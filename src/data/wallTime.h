// Wall-clock time in seconds (gettimeofday), used for all timings since
// CPU time is not meaningful with OpenMP threads.

#ifndef WALLTIME_H
#define WALLTIME_H

#include <time.h>
#include <sys/time.h>

static double getWallTime(){
    struct timeval time;
    if (gettimeofday(&time,NULL)){
        //  Handle error
        return 0;
    }
    return (double)time.tv_sec + (double)time.tv_usec * .000001;
}

#endif
