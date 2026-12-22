#==============================================================================
# C tests of the bouncing ball (built only with -DMODEL=bouncing_ball)
#==============================================================================

# What the FMU cannot show: the impacts processed at the end of the step in
# frames of 1 ms, and the cost of a frame, on copies of the definition with
# another eventLocation
add_executable(test_bouncing_ball_frames test_bouncing_ball_frames.c)
target_link_libraries(test_bouncing_ball_frames PRIVATE ${LIB_NAME}_static unity)
csfmu_enable_warnings(test_bouncing_ball_frames)

add_test(NAME test_bouncing_ball_frames COMMAND test_bouncing_ball_frames)
