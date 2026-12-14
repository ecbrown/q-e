# Copyright (C) 2026 Eric Brown
###########################################################
# Direct libaim 0.0.1 C17 Bridge (OFF by default)
###########################################################
if(QE_ENABLE_AIM_DIRECT)
    message(STATUS "Enabling direct libaim 0.0.1 C17 bridge")
    add_subdirectory(aim)
else()
    add_library(qe_aim_direct INTERFACE)
    qe_install_targets(qe_aim_direct)
endif()
