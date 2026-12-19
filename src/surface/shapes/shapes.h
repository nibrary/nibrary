#pragma once

#include "shapePrimitives.h"

NIBR::Surface makePointer_AntNeuro();
NIBR::Surface make3DAxis(float length, float radius);
NIBR::Surface make3DAxis(float* origin, float* xAxis, float* yAxis, float* zAxis, float length, float radius, float coneLength);
NIBR::Surface makeSphereWithRibbons(float* origin, float sphereRadius, float ribbonThickness);
