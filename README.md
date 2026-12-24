# Hexapod kinematics

**How do the velocities of three supporting legs constrain the motion of a six-legged robot?** This MATLAB study connects the geometry of one leg to the pose and velocity of the body. The model files are the best starting point.

### Trace the kinematics

| Level | Forward direction | Inverse direction |
| --- | --- | --- |
| Leg geometry | [Foot pose from joint angles](matlab/Model_Direct_Patte.m) | [Body pose to a leg configuration](matlab/MGI_Base_vers_Patte.m) |
| Leg velocity | [Foot velocity and Jacobian](matlab/MCD_Patte.m) | [Joint rates and Jacobian determinant](matlab/MCI_Patte.m) |
| Body geometry | [Body pose from contacts](matlab/MGD_Base.m) | [Required leg configurations](matlab/MGI_Base.m) |
| Body velocity | [Stacked contact constraints](matlab/MCD_Base_New.m) | [Desired motion to joint rates](matlab/MCI_Base_New.m) |

The [body velocity routine](matlab/MCD_Base_New.m) assembles three leg Jacobians, transforms them into a shared frame and uses a pseudoinverse to estimate the motion consistent with the supporting feet.

### Gait experiments

[Waypoint motion](matlab/hexapode_waypoints.m) · [Diagonal motion](matlab/hexapode_diag.m) · [Rotation](matlab/hexapode_rotation.m) · [Swing trajectory](matlab/Gen_Traj_Swing.m)

Keep the 14 original MATLAB files together. They use robotics and spatial-math utilities such as transl and skew. The gait scripts are development snapshots. Some calls in the waypoint and diagonal scripts use a different argument list from the saved swing generator. Treat those scripts as design studies. The collection makes no walking or hardware performance claim.

---

[Taha Souhail Haddaoui](https://github.com/tahahdsouhail) · [Research portfolio](https://tahahdsouhail.github.io/research/#hexapod) · [Academic CV](https://tahahdsouhail.github.io/research/Haddaoui_Research_CV.pdf)
