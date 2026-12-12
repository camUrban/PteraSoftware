"""This module contains classes to test functions in the transformations module."""

import unittest

import numpy as np
import numpy.testing as npt

import pterasoftware as ps
from pterasoftware import _transformations


class TestGenerateRotT(unittest.TestCase):
    """This class contains methods for testing the generate_rot_T function."""

    def test_identity_transformations(self) -> None:
        """Tests that zero angles produce identity matrices for all configurations.

        :return: None
        """
        zero_angles = np.array([0.0, 0.0, 0.0])

        # Test all combinations of passive/active and intrinsic/extrinsic
        for passive in [True, False]:
            for intrinsic in [True, False]:
                for order in ["xyz", "xzy", "yxz", "yzx", "zxy", "zyx"]:
                    with self.subTest(
                        passive=passive, intrinsic=intrinsic, order=order
                    ):
                        T = _transformations.generate_rot_T(
                            zero_angles, passive, intrinsic, order
                        )
                        npt.assert_allclose(T, np.eye(4), atol=1e-14)

    def test_transformation_matrix_structure(self) -> None:
        """Tests that transformation matrices have correct 4x4 structure.

        :return: None
        """
        angles = np.array([30.0, 45.0, 60.0])

        for passive in [True, False]:
            for intrinsic in [True, False]:
                for order in ["xyz", "zyx"]:  # Test representative orders
                    with self.subTest(
                        passive=passive, intrinsic=intrinsic, order=order
                    ):
                        T = _transformations.generate_rot_T(
                            angles, passive, intrinsic, order
                        )

                        # Test output shape
                        self.assertEqual(T.shape, (4, 4))

                        # Test that translation part is zero
                        expected_translation = np.array([0.0, 0.0, 0.0])
                        npt.assert_array_equal(T[:3, 3], expected_translation)

                        # Test that bottom row is [0, 0, 0, 1]
                        expected_bottom = np.array([0.0, 0.0, 0.0, 1.0])
                        npt.assert_array_equal(T[3, :], expected_bottom)

                        # Test determinant is 1
                        det = np.linalg.det(T)
                        self.assertAlmostEqual(det, 1.0, places=14)

    def test_passive_vs_active_relationship(self) -> None:
        """Tests that passive and active rotation components are transposes.

        :return: None
        """
        angles = np.array([30.0, 45.0, 60.0])

        for intrinsic in [True, False]:
            for order in ["xyz", "xzy", "yxz", "yzx", "zxy", "zyx"]:
                with self.subTest(intrinsic=intrinsic, order=order):
                    T_passive = _transformations.generate_rot_T(
                        angles, True, intrinsic, order
                    )
                    T_active = _transformations.generate_rot_T(
                        angles, False, intrinsic, order
                    )

                    # Extract rotation parts
                    R_passive = T_passive[:3, :3]
                    R_active = T_active[:3, :3]

                    npt.assert_allclose(R_passive, R_active.T, atol=1e-14)

    def test_intrinsic_vs_extrinsic_relationship(self) -> None:
        """Tests the relationship between intrinsic and extrinsic rotations.

        For the same angles, intrinsic rotations with order ABC should equal extrinsic
        rotations with reversed order CBA.

        :return: None
        """
        angles = np.array([20.0, 30.0, 40.0])

        # Test pairs of orders that should be equivalent
        order_pairs = [
            ("xyz", "zyx"),
            ("xzy", "yzx"),
            ("yxz", "zxy"),
            ("yzx", "xzy"),
            ("zxy", "yxz"),
            ("zyx", "xyz"),
        ]

        for passive in [True, False]:
            for intrinsic_order, extrinsic_order in order_pairs:
                with self.subTest(
                    passive=passive,
                    intrinsic_order=intrinsic_order,
                    extrinsic_order=extrinsic_order,
                ):
                    T_intrinsic = _transformations.generate_rot_T(
                        angles, passive, True, intrinsic_order
                    )
                    T_extrinsic = _transformations.generate_rot_T(
                        angles, passive, False, extrinsic_order
                    )

                    # Extract rotation parts
                    R_intrinsic = T_intrinsic[:3, :3]
                    R_extrinsic = T_extrinsic[:3, :3]

                    npt.assert_allclose(R_intrinsic, R_extrinsic, atol=1e-14)

    def test_rotation_matrix_properties(self) -> None:
        """Tests that rotation components satisfy rotation matrix properties.

        Tests: determinant = 1, orthogonality (R.T @ R = I), and proper rotation.

        :return: None
        """
        # Test with various angle combinations
        test_angles = [
            np.array([0.0, 0.0, 0.0]),
            np.array([30.0, 0.0, 0.0]),
            np.array([0.0, 45.0, 0.0]),
            np.array([0.0, 0.0, 60.0]),
            np.array([30.0, 45.0, 60.0]),
            np.array([90.0, 0.0, 90.0]),
            np.array([180.0, 90.0, 45.0]),
            np.array([-30.0, -45.0, -60.0]),
        ]

        for angles in test_angles:
            for passive in [True, False]:
                for intrinsic in [True, False]:
                    for order in ["xyz", "zyx"]:  # Test representative orders
                        with self.subTest(
                            angles=angles,
                            passive=passive,
                            intrinsic=intrinsic,
                            order=order,
                        ):
                            T = _transformations.generate_rot_T(
                                angles, passive, intrinsic, order
                            )
                            R = T[:3, :3]  # Extract rotation part

                            # Test determinant = 1 (proper rotation)
                            det = np.linalg.det(R)
                            self.assertAlmostEqual(det, 1.0, places=14)

                            # Test orthogonality: R.T @ R = I
                            identity_test = R.T @ R
                            npt.assert_allclose(identity_test, np.eye(3), atol=1e-14)

                            # Test that R @ R.T = I
                            identity_test2 = R @ R.T
                            npt.assert_allclose(identity_test2, np.eye(3), atol=1e-14)

    def test_specific_known_active_rotations(self) -> None:
        """Tests specific active rotations with analytically known results.

        :return: None
        """
        # Test 90-degree rotation about x axis (order "xyz", only first angle)
        angles_x90 = np.array([90.0, 0.0, 0.0])
        R_act_x90_expected = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])

        T_act_x90 = _transformations.generate_rot_T(angles_x90, False, True, "xyz")
        R_act_x90 = T_act_x90[:3, :3]
        npt.assert_allclose(R_act_x90, R_act_x90_expected, atol=1e-14)

        # Test 90-degree rotation about y axis (order "xyz", only second angle)
        angles_y90 = np.array([0.0, 90.0, 0.0])
        R_act_y90_expected = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])

        T_act_y90 = _transformations.generate_rot_T(angles_y90, False, True, "xyz")
        R_act_y90 = T_act_y90[:3, :3]
        npt.assert_allclose(R_act_y90, R_act_y90_expected, atol=1e-14)

        # Test 90-degree rotation about z axis (order "xyz", only third angle)
        angles_z90 = np.array([0.0, 0.0, 90.0])
        R_act_z90_expected = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])

        T_act_z90 = _transformations.generate_rot_T(angles_z90, False, True, "xyz")
        R_act_z90 = T_act_z90[:3, :3]
        npt.assert_allclose(R_act_z90, R_act_z90_expected, atol=1e-14)

    def test_specific_known_passive_rotations(self) -> None:
        """Tests specific passive rotations with analytically known results.

        :return: None
        """
        # Test 90-degree rotation about x axis (order "xyz", only first angle)
        angles_x90 = np.array([90.0, 0.0, 0.0])
        v_A = np.array([0.0, 1.0, 0.0])
        v_B_expected = np.array([0.0, 0.0, -1.0])

        T_pas_x90 = _transformations.generate_rot_T(angles_x90, True, True, "xyz")
        R_pas_x90 = T_pas_x90[:3, :3]
        v_B = R_pas_x90 @ v_A
        npt.assert_allclose(v_B, v_B_expected, atol=1e-14)

        # Test 90-degree rotation about y axis (order "xyz", only second angle)
        angles_y90 = np.array([0.0, 90.0, 0.0])
        v_A = np.array([0.0, 0.0, 1.0])
        v_B_expected = np.array([-1.0, 0.0, 0.0])

        T_pas_y90 = _transformations.generate_rot_T(angles_y90, True, True, "xyz")
        R_pas_y90 = T_pas_y90[:3, :3]
        v_B = R_pas_y90 @ v_A
        npt.assert_allclose(v_B, v_B_expected, atol=1e-14)

        # Test 90-degree rotation about z axis (order "xyz", only third angle)
        angles_z90 = np.array([0.0, 0.0, 90.0])
        v_A = np.array([1.0, 0.0, 0.0])
        v_B_expected = np.array([0.0, -1.0, 0])

        T_pas_z90 = _transformations.generate_rot_T(angles_z90, True, True, "xyz")
        R_pas_z90 = T_pas_z90[:3, :3]
        v_B = R_pas_z90 @ v_A
        npt.assert_allclose(v_B, v_B_expected, atol=1e-14)

    def test_composition_properties(self) -> None:
        """Tests composition properties of rotations.

        Tests that applying rotations in sequence equals the composed matrix.

        :return: None
        """
        # Test vector
        test_vector = np.array([1.0, 2.0, 3.0])

        # Two sets of angles
        angles1 = np.array([30.0, 0.0, 0.0])
        angles2 = np.array([0.0, 45.0, 0.0])

        # Get individual rotation matrices
        T1 = _transformations.generate_rot_T(angles1, False, True, "xyz")
        T2 = _transformations.generate_rot_T(angles2, False, True, "xyz")
        R1 = T1[:3, :3]
        R2 = T2[:3, :3]

        # Apply rotations sequentially
        v_rotated_sequential = R2 @ (R1 @ test_vector)

        # Apply rotations sequentially without parentheses
        v_rotated_sequential_no_parentheses = R2 @ R1 @ test_vector

        # Apply composed rotation
        R_composed = R2 @ R1
        v_rotated_composed = R_composed @ test_vector

        npt.assert_allclose(
            v_rotated_sequential, v_rotated_sequential_no_parentheses, atol=1e-14
        )
        npt.assert_allclose(v_rotated_sequential, v_rotated_composed, atol=1e-14)

    def test_large_angle_handling(self) -> None:
        """Tests handling of large angles beyond +/-180 degrees.

        :return: None
        """
        # Large angles that should be equivalent to smaller ones due to periodicity
        large_angles = np.array([450.0, -270.0, 720.0])  # Equivalent to [90, 90, 0]
        equivalent_angles = np.array([90.0, 90.0, 0.0])

        for passive in [True, False]:
            for intrinsic in [True, False]:
                for order in ["xyz", "zyx"]:
                    with self.subTest(
                        passive=passive, intrinsic=intrinsic, order=order
                    ):
                        T_large = _transformations.generate_rot_T(
                            large_angles, passive, intrinsic, order
                        )
                        T_equivalent = _transformations.generate_rot_T(
                            equivalent_angles, passive, intrinsic, order
                        )

                        # Extract rotation parts
                        R_large = T_large[:3, :3]
                        R_equivalent = T_equivalent[:3, :3]

                        # Should produce the same rotation matrix
                        npt.assert_allclose(R_large, R_equivalent, atol=1e-14)

    def test_different_orders(self) -> None:
        """Tests all valid Tait-Bryan rotation orders.

        Ensures all six valid orders produce valid transformation matrices.

        :return: None
        """
        angles = np.array([30.0, 45.0, 60.0])
        valid_orders = ["xyz", "xzy", "yxz", "yzx", "zxy", "zyx"]

        for order in valid_orders:
            with self.subTest(order=order):
                for passive in [True, False]:
                    for intrinsic in [True, False]:
                        T = _transformations.generate_rot_T(
                            angles, passive, intrinsic, order
                        )
                        R = T[:3, :3]  # Extract rotation part

                        # Should be a valid rotation matrix
                        det = np.linalg.det(R)
                        self.assertAlmostEqual(det, 1.0, places=14)

                        identity_test = R.T @ R
                        npt.assert_allclose(identity_test, np.eye(3), atol=1e-14)

    def test_edge_case_angles(self) -> None:
        """Tests edge case angle values.

        :return: None
        """
        edge_case_angles = [
            np.array([0.0, 0.0, 0.0]),  # All zeros
            np.array([180.0, 0.0, 0.0]),  # 180 degree rotation
            np.array([0.0, 180.0, 0.0]),  # 180 degree rotation
            np.array([0.0, 0.0, 180.0]),  # 180 degree rotation
            np.array([180.0, 180.0, 180.0]),  # All 180 degrees
            np.array([360.0, 0.0, 0.0]),  # Full rotation
            np.array([-180.0, 0.0, 0.0]),  # Negative 180
        ]

        for angles in edge_case_angles:
            with self.subTest(angles=angles):
                for passive in [True, False]:
                    T = _transformations.generate_rot_T(angles, passive, True, "xyz")
                    R = T[:3, :3]  # Extract rotation part

                    # Should be a valid rotation matrix
                    det = np.linalg.det(R)
                    self.assertAlmostEqual(det, 1.0, places=14)

                    identity_test = R.T @ R
                    npt.assert_allclose(identity_test, np.eye(3), atol=1e-14)

    def test_homogeneous_coordinate_transformations(self) -> None:
        """Tests transformation of homogeneous coordinates.

        :return: None
        """
        # Test rotation of position vectors
        T_rot_act_z90 = _transformations.generate_rot_T(
            np.array([0.0, 0.0, 90.0]), False, True, "xyz"
        )

        # Test position vector [1, 0, 0] -> should become [0, 1, 0]
        pos_vec = np.array([1.0, 0.0, 0.0])
        transformed_pos = _transformations.apply_T_to_vectors(
            T_rot_act_z90, pos_vec, True
        )

        expected_transformed = np.array([0.0, 1.0, 0.0])
        npt.assert_allclose(transformed_pos, expected_transformed, atol=1e-14)

        # Test direction vector [1, 0, 0] -> should become [0, 1, 0]
        dir_vec = np.array([1.0, 0.0, 0.0])
        transformed_dir = _transformations.apply_T_to_vectors(
            T_rot_act_z90, dir_vec, False
        )

        expected_transformed_dir = np.array([0.0, 1.0, 0.0])
        npt.assert_allclose(transformed_dir, expected_transformed_dir, atol=1e-14)


class TestGenerate2DRotR(unittest.TestCase):
    """This class contains methods for testing the generate_2D_rot_R function."""

    def test_identity_transformations(self) -> None:
        """Tests that zero angles produce identity matrices for all configurations.

        :return: None
        """
        for passive in [True, False]:
            with self.subTest(passive=passive):
                R = _transformations.generate_2D_rot_R(0.0, passive)
                npt.assert_allclose(R, np.eye(2), atol=1e-14)

    def test_rotation_matrix_properties(self) -> None:
        """Tests that rotation components satisfy rotation matrix properties.

        Tests: determinant = 1 and orthogonality (R.T @ R = I).

        :return: None
        """
        test_angles = [0.0, 30.0, 45.0, 90.0, 180.0, -45.0]

        for angle in test_angles:
            for passive in [True, False]:
                with self.subTest(angle=angle, passive=passive):
                    R = _transformations.generate_2D_rot_R(angle, passive)

                    # Test output shape
                    self.assertEqual(R.shape, (2, 2))

                    # Test determinant = 1 (proper rotation)
                    det = np.linalg.det(R)
                    self.assertAlmostEqual(det, 1.0, places=14)

                    # Test orthogonality: R.T @ R = I
                    identity_test = R.T @ R
                    npt.assert_allclose(identity_test, np.eye(2), atol=1e-14)

                    # Test that R @ R.T = I
                    identity_test2 = R @ R.T
                    npt.assert_allclose(identity_test2, np.eye(2), atol=1e-14)

    def test_passive_vs_active_relationship(self) -> None:
        """Tests that passive and active rotation components are transposes.

        :return: None
        """
        angles = [30.0, 45.0, 60.0, -15.0]

        for angle in angles:
            with self.subTest(angle=angle):
                R_passive = _transformations.generate_2D_rot_R(angle, True)
                R_active = _transformations.generate_2D_rot_R(angle, False)

                npt.assert_allclose(R_passive, R_active.T, atol=1e-14)

    def test_specific_known_rotations(self) -> None:
        """Tests specific active and passive rotations with analytically known results.

        :return: None
        """
        # 90 degrees active
        R_act_90_expected = np.array([[0.0, -1.0], [1.0, 0.0]])
        R_act_90 = _transformations.generate_2D_rot_R(90.0, False)
        npt.assert_allclose(R_act_90, R_act_90_expected, atol=1e-14)

        # 90 degrees passive
        R_pas_90_expected = np.array([[0.0, 1.0], [-1.0, 0.0]])
        R_pas_90 = _transformations.generate_2D_rot_R(90.0, True)
        npt.assert_allclose(R_pas_90, R_pas_90_expected, atol=1e-14)

        # 180 degrees active
        R_act_180_expected = np.array([[-1.0, 0.0], [0.0, -1.0]])
        R_act_180 = _transformations.generate_2D_rot_R(180.0, False)
        npt.assert_allclose(R_act_180, R_act_180_expected, atol=1e-14)

    def test_large_angle_handling(self) -> None:
        """Tests handling of large angles beyond +/-180 degrees.

        :return: None
        """
        # 450 degrees is equivalent to 90 degrees
        R_large = _transformations.generate_2D_rot_R(450.0, False)
        R_equivalent = _transformations.generate_2D_rot_R(90.0, False)

        npt.assert_allclose(R_large, R_equivalent, atol=1e-14)

        # -270 degrees is equivalent to 90 degrees
        R_neg = _transformations.generate_2D_rot_R(-270.0, False)
        npt.assert_allclose(R_neg, R_equivalent, atol=1e-14)

    def test_edge_case_angles(self) -> None:
        """Tests edge case angle values.

        :return: None
        """
        edge_case_angles = [
            180.0,
            -180.0,
            360.0,
            -360.0,
        ]

        for angle in edge_case_angles:
            with self.subTest(angle=angle):
                for passive in [True, False]:
                    R = _transformations.generate_2D_rot_R(angle, passive)

                    # Should be a valid rotation matrix
                    det = np.linalg.det(R)
                    self.assertAlmostEqual(det, 1.0, places=14)

                    identity_test = R.T @ R
                    npt.assert_allclose(identity_test, np.eye(2), atol=1e-14)

        # 360 and -360 should both produce identity
        R_360 = _transformations.generate_2D_rot_R(360.0, False)
        npt.assert_allclose(R_360, np.eye(2), atol=1e-14)

        R_neg_360 = _transformations.generate_2D_rot_R(-360.0, False)
        npt.assert_allclose(R_neg_360, np.eye(2), atol=1e-14)

        # 180 and -180 should produce the same matrix
        R_180 = _transformations.generate_2D_rot_R(180.0, False)
        R_neg_180 = _transformations.generate_2D_rot_R(-180.0, False)
        npt.assert_allclose(R_180, R_neg_180, atol=1e-14)


class TestGenerateTransT(unittest.TestCase):
    """This class contains methods for testing the generate_trans_T function."""

    def test_passive_transformations_with_homog_coords(self) -> None:
        """Tests passive translation transformations on generated homogeneous
        coordinates.

        :return: None
        """
        # Test passive transformation with position vector
        b_A_a = np.array([1.0, 2.0, 3.0])
        c_A_a = np.array([5.0, 6.0, 7.0])

        T_trans_pas = _transformations.generate_trans_T(b_A_a, True)
        c_A_b = _transformations.apply_T_to_vectors(T_trans_pas, c_A_a, True)

        # For passive transformation: new_position = old_position - translation
        expected_c_A_b = c_A_a - b_A_a
        npt.assert_array_equal(c_A_b, expected_c_A_b)

    def test_active_transformation_homog_coords(self) -> None:
        """Tests active translation transformations on homogeneous coordinates.

        :return: None
        """
        # Test active transformations
        cPrime_A_c = np.array([1.0, 2.0, 3.0])
        c_A_a = np.array([5.0, 6.0, 7.0])

        # Test active transformation with position vector
        T_trans_act = _transformations.generate_trans_T(cPrime_A_c, False)
        cPrime_A_a = _transformations.apply_T_to_vectors(T_trans_act, c_A_a, True)

        # For active transformation: new_position = old_position + translation
        expected_cPrime_A_a = c_A_a + cPrime_A_c
        npt.assert_array_equal(cPrime_A_a, expected_cPrime_A_a)

    def test_zero_translation(self) -> None:
        """Tests with zero translation vector.

        :return: None
        """
        zero_translation = np.array([0.0, 0.0, 0.0])

        # Test passive with zero translation
        T_passive_zero = _transformations.generate_trans_T(zero_translation, True)
        npt.assert_array_equal(T_passive_zero, np.eye(4))

        # Test active with zero translation
        T_active_zero = _transformations.generate_trans_T(zero_translation, False)
        npt.assert_array_equal(T_active_zero, np.eye(4))

    def test_transformation_properties(self) -> None:
        """Tests properties of transformation matrices.

        :return: None
        """
        translations = np.array([1.0, 2.0, 3.0])

        for passive in [True, False]:
            with self.subTest(passive=passive):
                T = _transformations.generate_trans_T(translations, passive)

                # Test output shape
                self.assertEqual(T.shape, (4, 4))

                # Test that rotation part is identity
                npt.assert_array_equal(T[:3, :3], np.eye(3))

                # Test that bottom row is [0, 0, 0, 1]
                expected_bottom = np.array([0.0, 0.0, 0.0, 1.0])
                npt.assert_array_equal(T[3, :], expected_bottom)

                # Test determinant is 1
                det = np.linalg.det(T)
                self.assertAlmostEqual(det, 1.0, places=14)

    def test_direction_vector_transformations(self) -> None:
        """Tests that direction vectors are unaffected by translation transformations.

        :return: None
        """
        # Generate passive and active transformation matrices.
        translation = np.array([1.0, 2.0, 3.0])
        T_trans_pas = _transformations.generate_trans_T(translation, True)
        T_trans_act = _transformations.generate_trans_T(translation, False)

        # Test that direction vectors are unaffected by translation
        direction = np.array([1.0, 0.0, 0.0])

        passive_transformed_direction = _transformations.apply_T_to_vectors(
            T_trans_pas, direction, False
        )
        active_transformed_direction = _transformations.apply_T_to_vectors(
            T_trans_act, direction, False
        )

        # Direction vectors should be unchanged by pure translation
        npt.assert_array_equal(passive_transformed_direction, direction)
        npt.assert_array_equal(active_transformed_direction, direction)


class TestGenerateReflectT(unittest.TestCase):
    """This class contains methods for testing the generate_reflect_T function."""

    def test_reflection_about_origin_planes(self) -> None:
        """Tests reflection about planes passing through the origin.

        :return: None
        """
        # Test reflection about xy plane (z=0, normal=[0,0,1])
        plane_point = np.array([0.0, 0.0, 0.0])
        plane_normal = np.array([0.0, 0.0, 1.0])

        T_reflect_act = _transformations.generate_reflect_T(
            plane_point, plane_normal, False
        )

        # Point [1, 2, 3] should reflect to [1, 2, -3]
        test_point = np.array([1.0, 2.0, 3.0])
        reflected_point = _transformations.apply_T_to_vectors(
            T_reflect_act, test_point, True
        )

        expected_reflected = np.array([1.0, 2.0, -3.0])
        npt.assert_allclose(reflected_point, expected_reflected, atol=1e-14)

        # Test reflection about xz plane (y=0, normal=[0,1,0])
        plane_normal_y = np.array([0.0, 1.0, 0.0])
        T_reflect_act_y = _transformations.generate_reflect_T(
            plane_point, plane_normal_y, False
        )

        reflected_point_y = _transformations.apply_T_to_vectors(
            T_reflect_act_y, test_point, True
        )

        expected_reflected_y = np.array([1.0, -2.0, 3.0])
        npt.assert_allclose(reflected_point_y, expected_reflected_y, atol=1e-14)

    def test_reflection_about_offset_planes(self) -> None:
        """Tests reflection about planes not passing through the origin.

        :return: None
        """
        # Test reflection about plane z=2 (normal=[0,0,1], point=[0,0,2])
        plane_point = np.array([0.0, 0.0, 2.0])
        plane_normal = np.array([0.0, 0.0, 1.0])

        T_reflect_act = _transformations.generate_reflect_T(
            plane_point, plane_normal, False
        )

        # Point [1, 2, 5] should reflect to [1, 2, -1]
        test_point = np.array([1.0, 2.0, 5.0])
        reflected_point = _transformations.apply_T_to_vectors(
            T_reflect_act, test_point, True
        )

        expected_reflected = np.array([1.0, 2.0, -1.0])
        npt.assert_allclose(reflected_point, expected_reflected, atol=1e-14)

        # Point on the plane should remain unchanged
        plane_test_point = np.array([3.0, 4.0, 2.0])
        reflected_plane_point = _transformations.apply_T_to_vectors(
            T_reflect_act, plane_test_point, True
        )

        npt.assert_allclose(reflected_plane_point, plane_test_point, atol=1e-14)

    def test_zero_length_normal_error(self) -> None:
        """Tests error handling for zero length normal vectors.

        :return: None
        """
        plane_point = np.array([0.0, 0.0, 0.0])
        zero_normal = np.array([0.0, 0.0, 0.0])

        with self.assertRaises(ValueError) as context:
            _transformations.generate_reflect_T(plane_point, zero_normal, False)

        self.assertIn(
            "plane_normal_A must have a non zero length.", str(context.exception)
        )

    def test_transformation_properties(self) -> None:
        """Tests properties of reflection transformation matrices.

        :return: None
        """
        plane_point = np.array([1.0, 1.0, 1.0])
        plane_normal = np.array([1.0, 1.0, 1.0])  # Will be normalized internally

        for passive in [True, False]:
            with self.subTest(passive=passive):
                T = _transformations.generate_reflect_T(
                    plane_point, plane_normal, passive
                )

                # Test output shape
                self.assertEqual(T.shape, (4, 4))

                # Test that bottom row is [0, 0, 0, 1]
                expected_bottom = np.array([0.0, 0.0, 0.0, 1.0])
                npt.assert_array_equal(T[3, :], expected_bottom)

                # Test determinant is -1 (proper reflection)
                det = np.linalg.det(T)
                self.assertAlmostEqual(det, -1.0, places=12)

                # Reflection part should have determinant -1
                reflection_det = np.linalg.det(T[:3, :3])
                self.assertAlmostEqual(reflection_det, -1.0, places=12)

    def test_symmetric_reflections(self) -> None:
        """Tests that double reflections return the original point.

        :return: None
        """
        plane_point = np.array([1.0, 2.0, 3.0])
        plane_normal = np.array([0.0, 1.0, 0.0])

        T_reflect_act = _transformations.generate_reflect_T(
            plane_point, plane_normal, False
        )

        test_point = np.array([5.0, 8.0, -2.0])

        # Apply reflection twice
        reflected_once = _transformations.apply_T_to_vectors(
            T_reflect_act, test_point, True
        )
        final_point = _transformations.apply_T_to_vectors(
            T_reflect_act, reflected_once, True
        )

        npt.assert_allclose(final_point, test_point, atol=1e-14)

    def test_normal_vector_normalization(self) -> None:
        """Tests that non-unit normal vectors are correctly normalized.

        :return: None
        """
        plane_point = np.array([0.0, 0.0, 0.0])
        # Use non-unit normal vector - should be normalized internally
        plane_normal = np.array([0.0, 0.0, 5.0])  # Should normalize to [0,0,1]

        T_reflect_act = _transformations.generate_reflect_T(
            plane_point, plane_normal, False
        )

        test_point = np.array([1.0, 2.0, 3.0])
        reflected_point = _transformations.apply_T_to_vectors(
            T_reflect_act, test_point, True
        )

        # Should give same result as unit normal [0,0,1]
        expected_reflected = np.array([1.0, 2.0, -3.0])
        npt.assert_allclose(reflected_point, expected_reflected, atol=1e-14)

    def test_passive_active_equivalence(self) -> None:
        """Tests that passive and active modes produce identical matrices.

        :return: None
        """
        plane_point = np.array([1.0, 2.0, 3.0])
        plane_normal = np.array([1.0, 0.0, 1.0])

        T_reflect_pas = _transformations.generate_reflect_T(
            plane_point, plane_normal, True
        )
        T_reflect_act = _transformations.generate_reflect_T(
            plane_point, plane_normal, False
        )

        # Matrices should be identical for reflections
        npt.assert_array_equal(T_reflect_pas, T_reflect_act)


class TestComposeTPas(unittest.TestCase):
    """This class contains methods for testing the compose_T_pas function."""

    def test_basic_passive_composition(self) -> None:
        """Tests basic passive transformation composition.

        :return: None
        """
        # Create translation and rotation transformations
        translation = np.array([1.0, 2.0, 3.0])
        angles = np.array([30.0, 0.0, 0.0])

        T1 = _transformations.generate_trans_T(translation, True)
        T2 = _transformations.generate_rot_T(angles, True, True, "xyz")

        # Test composition
        T_composed = _transformations.compose_T_pas(T1, T2)

        # Test that result has correct structure
        self.assertEqual(T_composed.shape, (4, 4))

        # Test that bottom row is [0, 0, 0, 1]
        expected_bottom = np.array([0.0, 0.0, 0.0, 1.0])
        npt.assert_array_equal(T_composed[3, :], expected_bottom)

    def test_composition_order(self) -> None:
        """Tests that composition order matters for non-commuting transformations.

        :return: None
        """
        translation = np.array([1.0, 0.0, 0.0])
        angles = np.array([0.0, 0.0, 90.0])

        T_trans = _transformations.generate_trans_T(translation, True)
        T_rot = _transformations.generate_rot_T(angles, True, True, "xyz")

        # Test different composition orders
        T1 = _transformations.compose_T_pas(T_trans, T_rot)  # Translation then rotation
        T2 = _transformations.compose_T_pas(T_rot, T_trans)  # Rotation then translation

        # Should produce different results for non-commuting transformations
        self.assertFalse(np.allclose(T1, T2))

    def test_identity_composition(self) -> None:
        """Tests composition with identity matrices.

        :return: None
        """
        identity = np.eye(4)
        translation = np.array([1.0, 2.0, 3.0])
        T_trans = _transformations.generate_trans_T(translation, True)

        # Composition with identity should leave transformation unchanged
        T_composed1 = _transformations.compose_T_pas(identity, T_trans)
        T_composed2 = _transformations.compose_T_pas(T_trans, identity)

        npt.assert_allclose(T_composed1, T_trans, atol=1e-14)
        npt.assert_allclose(T_composed2, T_trans, atol=1e-14)

    def test_inverse_composition(self) -> None:
        """Tests composition with inverse transformations.

        :return: None
        """
        translation = np.array([1.0, 2.0, 3.0])
        T_trans = _transformations.generate_trans_T(translation, True)
        T_trans_inv = _transformations.invert_T_pas(T_trans)

        # Composition with inverse should yield identity
        T_composed1 = _transformations.compose_T_pas(T_trans, T_trans_inv)
        T_composed2 = _transformations.compose_T_pas(T_trans_inv, T_trans)

        npt.assert_allclose(T_composed1, np.eye(4), atol=1e-14)
        npt.assert_allclose(T_composed2, np.eye(4), atol=1e-14)

    def test_multiple_transformations(self) -> None:
        """Tests composition of multiple transformations.

        :return: None
        """
        # Create three different transformations
        T1 = _transformations.generate_trans_T(np.array([1.0, 0.0, 0.0]), True)
        T2 = _transformations.generate_rot_T(
            np.array([0.0, 0.0, 90.0]), True, True, "xyz"
        )
        T3 = _transformations.generate_trans_T(np.array([0.0, 1.0, 0.0]), True)

        # Test composition of multiple matrices
        T_composed = _transformations.compose_T_pas(T1, T2, T3)

        # Test that result has correct structure
        self.assertEqual(T_composed.shape, (4, 4))

        # Test determinant (should be 1 for proper transformations)
        det = np.linalg.det(T_composed)
        self.assertAlmostEqual(det, 1.0, places=12)

    def test_rotation_translation_composition(self) -> None:
        """Tests composition of rotation and translation transformations.

        :return: None
        """
        # Test vector
        test_vector = np.array([1.0, 0.0, 0.0])

        # Individual transformations
        T_rot = _transformations.generate_rot_T(
            np.array([0.0, 0.0, 90.0]), True, True, "xyz"
        )
        T_trans = _transformations.generate_trans_T(np.array([1.0, 1.0, 0.0]), True)

        # Composed transformation
        T_composed = _transformations.compose_T_pas(T_rot, T_trans)

        # Apply transformations sequentially
        v1 = _transformations.apply_T_to_vectors(T_rot, test_vector, True)
        v2 = _transformations.apply_T_to_vectors(T_trans, v1, True)

        # Apply composed transformation
        v_composed = _transformations.apply_T_to_vectors(T_composed, test_vector, True)

        # Results should be identical
        npt.assert_allclose(v2, v_composed, atol=1e-14)

    def test_matrix_properties(self) -> None:
        """Tests properties of composed transformation matrices.

        :return: None
        """
        # Create various transformations
        T1 = _transformations.generate_rot_T(
            np.array([30.0, 0.0, 0.0]), True, True, "xyz"
        )
        T2 = _transformations.generate_trans_T(np.array([1.0, 2.0, 3.0]), True)
        T3 = _transformations.generate_rot_T(
            np.array([0.0, 45.0, 0.0]), True, True, "xyz"
        )

        T_composed = _transformations.compose_T_pas(T1, T2, T3)

        # Test output shape
        self.assertEqual(T_composed.shape, (4, 4))

        # Test that bottom row is [0, 0, 0, 1]
        expected_bottom = np.array([0.0, 0.0, 0.0, 1.0])
        npt.assert_array_equal(T_composed[3, :], expected_bottom)

        # Test determinant is 1
        det = np.linalg.det(T_composed)
        self.assertAlmostEqual(det, 1.0, places=12)

    def test_empty_chain_raises(self) -> None:
        """Tests that passing an empty transformation chain results in a value error.

        :return: None
        """
        with self.assertRaises(ValueError):
            _transformations.compose_T_pas()

    def test_specific_known_passive_composition(self) -> None:
        """Tests specific composition of passive transformations with a known result.

        :return: None
        """
        # Goal: c_B_b, "the position of point c (in B axes, relative to point b)"

        # Given: The position of point c (in A axes, relative to point a).
        c_A_a = np.array([0.5, -1.0, 2.0])

        # Given: The position of point b (in A axes, relative to point a).
        b_A_a = np.array([1.0, 2.0, 0.5])

        # Given: The orientation of B axes relative to A axes using an intrinsic zy'x"
        # rotation.
        angles_A_to_B_izyx = np.array([0.0, 0.0, 90.0])

        T_rot_pas_A_to_B = _transformations.generate_rot_T(
            angles_A_to_B_izyx, passive=True, intrinsic=True, order="zyx"
        )
        T_trans_pas_A_a_to_A_b = _transformations.generate_trans_T(b_A_a, passive=True)

        T_pas_A_a_to_B_b = _transformations.compose_T_pas(
            T_trans_pas_A_a_to_A_b, T_rot_pas_A_to_B
        )

        c_B_b = _transformations.apply_T_to_vectors(
            T_pas_A_a_to_B_b, c_A_a, is_position=True
        )

        # Expected value calculated using CAD model
        c_B_b_expected = np.array([-3.0, 0.5, 1.5])

        npt.assert_allclose(c_B_b, c_B_b_expected)


class TestComposeTAct(unittest.TestCase):
    """This class contains methods for testing the compose_T_act function."""

    def test_basic_active_composition(self) -> None:
        """Tests basic active transformation composition.

        :return: None
        """
        # Create translation and rotation transformations
        translation = np.array([1.0, 2.0, 3.0])
        angles = np.array([0.0, 0.0, 45.0])

        T1 = _transformations.generate_trans_T(translation, False)
        T2 = _transformations.generate_rot_T(angles, False, True, "xyz")

        # Test composition
        T_composed = _transformations.compose_T_act(T1, T2)

        # Test that result has correct structure
        self.assertEqual(T_composed.shape, (4, 4))

        # Test that bottom row is [0, 0, 0, 1]
        expected_bottom = np.array([0.0, 0.0, 0.0, 1.0])
        npt.assert_array_equal(T_composed[3, :], expected_bottom)

    def test_composition_vs_manual(self) -> None:
        """Tests composition against manual matrix multiplication.

        :return: None
        """
        # Create transformations
        T1 = _transformations.generate_rot_T(
            np.array([30.0, 0.0, 0.0]), False, True, "xyz"
        )
        T2 = _transformations.generate_trans_T(np.array([1.0, 2.0, 3.0]), False)

        # Test composed matrix
        T_composed = _transformations.compose_T_act(T1, T2)

        # Manual composition for active transformations
        T_manual = T2 @ T1

        npt.assert_allclose(T_composed, T_manual, atol=1e-14)

    def test_identity_composition(self) -> None:
        """Tests composition with identity matrices.

        :return: None
        """
        identity = np.eye(4)
        rotation = np.array([30.0, 45.0, 60.0])
        T_rot = _transformations.generate_rot_T(rotation, False, True, "xyz")

        # Composition with identity should leave transformation unchanged
        T_composed1 = _transformations.compose_T_act(identity, T_rot)
        T_composed2 = _transformations.compose_T_act(T_rot, identity)

        npt.assert_allclose(T_composed1, T_rot, atol=1e-14)
        npt.assert_allclose(T_composed2, T_rot, atol=1e-14)

    def test_inverse_composition(self) -> None:
        """Tests composition with inverse transformations.

        :return: None
        """
        rotation = np.array([30.0, 45.0, 60.0])
        T_rot = _transformations.generate_rot_T(rotation, False, True, "xyz")
        T_rot_inv = _transformations.invert_T_act(T_rot)

        # Composition with inverse should yield identity
        T_composed1 = _transformations.compose_T_act(T_rot, T_rot_inv)
        T_composed2 = _transformations.compose_T_act(T_rot_inv, T_rot)

        npt.assert_allclose(T_composed1, np.eye(4), atol=1e-14)
        npt.assert_allclose(T_composed2, np.eye(4), atol=1e-14)

    def test_multiple_transformations(self) -> None:
        """Tests composition of multiple transformations.

        :return: None
        """
        # Create four different transformations
        T1 = _transformations.generate_rot_T(
            np.array([30.0, 0.0, 0.0]), False, True, "xyz"
        )
        T2 = _transformations.generate_trans_T(np.array([1.0, 0.0, 0.0]), False)
        T3 = _transformations.generate_rot_T(
            np.array([0.0, 45.0, 0.0]), False, True, "xyz"
        )
        T4 = _transformations.generate_trans_T(np.array([0.0, 1.0, 0.0]), False)

        # Test composition of multiple matrices
        T_composed = _transformations.compose_T_act(T1, T2, T3, T4)

        # Test that result has correct structure
        self.assertEqual(T_composed.shape, (4, 4))

        # Test determinant (should be 1 for proper transformations)
        det = np.linalg.det(T_composed)
        self.assertAlmostEqual(det, 1.0, places=12)

    def test_matrix_properties(self) -> None:
        """Tests properties of composed transformation matrices.

        :return: None
        """
        # Create various transformations
        T1 = _transformations.generate_reflect_T(
            np.array([0.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]), False
        )
        T2 = _transformations.generate_rot_T(
            np.array([0.0, 0.0, 90.0]), False, True, "xyz"
        )
        T3 = _transformations.generate_trans_T(np.array([2.0, 3.0, 1.0]), False)

        T_composed = _transformations.compose_T_act(T1, T2, T3)

        # Test output shape
        self.assertEqual(T_composed.shape, (4, 4))

        # Test that bottom row is [0, 0, 0, 1]
        expected_bottom = np.array([0.0, 0.0, 0.0, 1.0])
        npt.assert_array_equal(T_composed[3, :], expected_bottom)

        # Test determinant is -1 (includes reflection)
        det = np.linalg.det(T_composed)
        self.assertAlmostEqual(det, -1.0, places=12)

    def test_empty_chain_raises(self) -> None:
        """Tests that passing an empty transformation chain results in a value error.

        :return: None
        """
        with self.assertRaises(ValueError):
            _transformations.compose_T_act()

    def test_specific_known_active_composition(self) -> None:
        """Tests specific composition of active transformations with a known result.

        :return: None
        """
        c_G = np.array([1.0, 2.0, 3.0])

        angles_act_izyx = np.array([0.0, 0.0, 90.0])
        t_G = np.array([10.0, 0.0, 0.0])

        rot_T_act = _transformations.generate_rot_T(
            angles_act_izyx, passive=False, intrinsic=True, order="zyx"
        )
        trans_T_act = _transformations.generate_trans_T(t_G, passive=False)

        T_act = _transformations.compose_T_act(rot_T_act, trans_T_act)

        cPrime_G = _transformations.apply_T_to_vectors(T_act, c_G, is_position=True)

        # Expected known value. If this expected value is confusing to you, and you
        # expect it to instead by np.array([-2.0, 11.0, 3.0]), see the note in the
        # docstrings of compose_T_act on world-fixed vs. body-fixed transformations.
        cPrime_G_expected = np.array([8.0, 1.0, 3.0])

        npt.assert_allclose(cPrime_G, cPrime_G_expected)


class TestInvertTPas(unittest.TestCase):
    """This class contains methods for testing the invert_T_pas function."""

    def test_translation_inversion(self) -> None:
        """Tests inversion of pure translation matrices.

        :return: None
        """
        translation = np.array([1.0, 2.0, 3.0])
        T_trans = _transformations.generate_trans_T(translation, True)
        T_trans_inv = _transformations.invert_T_pas(T_trans)

        # Test that T @ T_inv = I
        result = T_trans @ T_trans_inv
        npt.assert_allclose(result, np.eye(4), atol=1e-14)

        # Test that T_inv @ T = I
        result2 = T_trans_inv @ T_trans
        npt.assert_allclose(result2, np.eye(4), atol=1e-14)

    def test_rotation_inversion(self) -> None:
        """Tests inversion of pure rotation matrices.

        :return: None
        """
        angles = np.array([30.0, 45.0, 60.0])
        T_rot = _transformations.generate_rot_T(angles, True, True, "xyz")
        T_rot_inv = _transformations.invert_T_pas(T_rot)

        # Test that T @ T_inv = I
        result = T_rot @ T_rot_inv
        npt.assert_allclose(result, np.eye(4), atol=1e-14)

        # Test that T_inv @ T = I
        result2 = T_rot_inv @ T_rot
        npt.assert_allclose(result2, np.eye(4), atol=1e-14)

    def test_reflection_inversion(self) -> None:
        """Tests inversion of pure reflection matrices.

        :return: None
        """
        plane_point = np.array([1.0, 2.0, 3.0])
        plane_normal = np.array([0.0, 1.0, 0.0])
        T_reflect = _transformations.generate_reflect_T(plane_point, plane_normal, True)
        T_reflect_inv = _transformations.invert_T_pas(T_reflect)

        # For reflections, the inverse should equal the original
        npt.assert_allclose(T_reflect_inv, T_reflect, atol=1e-14)

        # Test that T @ T_inv = I
        result = T_reflect @ T_reflect_inv
        npt.assert_allclose(result, np.eye(4), atol=1e-14)

    def test_combined_transformation_inversion(self) -> None:
        """Tests inversion of combined transformations.

        :return: None
        """
        # Create composed transformation
        T1 = _transformations.generate_rot_T(
            np.array([30.0, 0.0, 0.0]), True, True, "xyz"
        )
        T2 = _transformations.generate_trans_T(np.array([1.0, 2.0, 3.0]), True)
        T_combined = _transformations.compose_T_pas(T1, T2)

        # Invert composed transformation
        T_combined_inv = _transformations.invert_T_pas(T_combined)

        # Test that T @ T_inv = I
        result = T_combined @ T_combined_inv
        npt.assert_allclose(result, np.eye(4), atol=1e-14)

        # Test that T_inv @ T = I
        result2 = T_combined_inv @ T_combined
        npt.assert_allclose(result2, np.eye(4), atol=1e-14)

    def test_identity_inversion(self) -> None:
        """Tests inversion of identity matrix.

        :return: None
        """
        identity = np.eye(4)
        identity_inv = _transformations.invert_T_pas(identity)

        # Inverse of identity should be identity
        npt.assert_allclose(identity_inv, identity, atol=1e-14)

    def test_double_inversion(self) -> None:
        """Tests that double inversion returns the original matrix.

        :return: None
        """
        # Create various transformations
        transformations = [
            _transformations.generate_trans_T(np.array([1.0, 2.0, 3.0]), True),
            _transformations.generate_rot_T(
                np.array([30.0, 45.0, 60.0]), True, True, "xyz"
            ),
            _transformations.generate_reflect_T(
                np.array([0.0, 0.0, 0.0]), np.array([1.0, 1.0, 0.0]), True
            ),
        ]

        for i, T in enumerate(transformations):
            with self.subTest(transformation=i):
                T_inv = _transformations.invert_T_pas(T)
                T_inv_inv = _transformations.invert_T_pas(T_inv)

                # Double inversion should return original
                npt.assert_allclose(T_inv_inv, T, atol=1e-14)

    def test_inversion_properties(self) -> None:
        """Tests mathematical properties of inverted matrices.

        :return: None
        """
        # Create transformation
        T1 = _transformations.generate_rot_T(
            np.array([45.0, 30.0, 60.0]), True, True, "xyz"
        )
        T2 = _transformations.generate_trans_T(np.array([2.0, 3.0, 1.0]), True)
        T_combined = _transformations.compose_T_pas(T1, T2)

        T_inv = _transformations.invert_T_pas(T_combined)

        # Test output shape
        self.assertEqual(T_inv.shape, (4, 4))

        # Test that bottom row is [0, 0, 0, 1]
        expected_bottom = np.array([0.0, 0.0, 0.0, 1.0])
        npt.assert_array_equal(T_inv[3, :], expected_bottom)

        # Test determinant (should be 1/det(original))
        det_original = np.linalg.det(T_combined)
        det_inv = np.linalg.det(T_inv)
        self.assertAlmostEqual(det_inv * det_original, 1.0, places=12)


class TestInvertTAct(unittest.TestCase):
    """This class contains methods for testing the invert_T_act function."""

    def test_translation_inversion(self) -> None:
        """Tests inversion of pure translation matrices.

        :return: None
        """
        translation = np.array([1.0, 2.0, 3.0])
        T_trans = _transformations.generate_trans_T(translation, False)
        T_trans_inv = _transformations.invert_T_act(T_trans)

        # Test that T @ T_inv = I
        result = T_trans @ T_trans_inv
        npt.assert_allclose(result, np.eye(4), atol=1e-14)

        # Test that T_inv @ T = I
        result2 = T_trans_inv @ T_trans
        npt.assert_allclose(result2, np.eye(4), atol=1e-14)

    def test_rotation_inversion(self) -> None:
        """Tests inversion of pure rotation matrices.

        :return: None
        """
        angles = np.array([30.0, 45.0, 60.0])
        T_rot = _transformations.generate_rot_T(angles, False, True, "xyz")
        T_rot_inv = _transformations.invert_T_act(T_rot)

        # Test that T @ T_inv = I
        result = T_rot @ T_rot_inv
        npt.assert_allclose(result, np.eye(4), atol=1e-14)

        # Test that T_inv @ T = I
        result2 = T_rot_inv @ T_rot
        npt.assert_allclose(result2, np.eye(4), atol=1e-14)

    def test_reflection_inversion(self) -> None:
        """Tests inversion of pure reflection matrices.

        :return: None
        """
        plane_point = np.array([1.0, 2.0, 3.0])
        plane_normal = np.array([0.0, 1.0, 0.0])
        T_reflect = _transformations.generate_reflect_T(
            plane_point, plane_normal, False
        )
        T_reflect_inv = _transformations.invert_T_act(T_reflect)

        # For reflections, the inverse should equal the original
        npt.assert_allclose(T_reflect_inv, T_reflect, atol=1e-14)

        # Test that T @ T_inv = I
        result = T_reflect @ T_reflect_inv
        npt.assert_allclose(result, np.eye(4), atol=1e-14)

    def test_combined_transformation_inversion(self) -> None:
        """Tests inversion of combined transformations.

        :return: None
        """
        # Create composed transformation
        T1 = _transformations.generate_rot_T(
            np.array([30.0, 0.0, 0.0]), False, True, "xyz"
        )
        T2 = _transformations.generate_trans_T(np.array([1.0, 2.0, 3.0]), False)
        T_combined = _transformations.compose_T_act(T1, T2)

        # Invert composed transformation
        T_combined_inv = _transformations.invert_T_act(T_combined)

        # Test that T @ T_inv = I
        result = T_combined @ T_combined_inv
        npt.assert_allclose(result, np.eye(4), atol=1e-14)

        # Test that T_inv @ T = I
        result2 = T_combined_inv @ T_combined
        npt.assert_allclose(result2, np.eye(4), atol=1e-14)

    def test_identity_inversion(self) -> None:
        """Tests inversion of identity matrix.

        :return: None
        """
        identity = np.eye(4)
        identity_inv = _transformations.invert_T_act(identity)

        # Inverse of identity should be identity
        npt.assert_allclose(identity_inv, identity, atol=1e-14)

    def test_double_inversion(self) -> None:
        """Tests that double inversion returns the original matrix.

        :return: None
        """
        # Create various transformations
        transformations = [
            _transformations.generate_trans_T(np.array([1.0, 2.0, 3.0]), False),
            _transformations.generate_rot_T(
                np.array([30.0, 45.0, 60.0]), False, True, "xyz"
            ),
            _transformations.generate_reflect_T(
                np.array([0.0, 0.0, 0.0]), np.array([1.0, 1.0, 0.0]), False
            ),
        ]

        for i, T in enumerate(transformations):
            with self.subTest(transformation=i):
                T_inv = _transformations.invert_T_act(T)
                T_inv_inv = _transformations.invert_T_act(T_inv)

                # Double inversion should return original
                npt.assert_allclose(T_inv_inv, T, atol=1e-14)

    def test_inversion_properties(self) -> None:
        """Tests mathematical properties of inverted matrices.

        :return: None
        """
        # Create transformation
        T1 = _transformations.generate_rot_T(
            np.array([45.0, 30.0, 60.0]), False, True, "xyz"
        )
        T2 = _transformations.generate_trans_T(np.array([2.0, 3.0, 1.0]), False)
        T_combined = _transformations.compose_T_act(T1, T2)

        T_inv = _transformations.invert_T_act(T_combined)

        # Test output shape
        self.assertEqual(T_inv.shape, (4, 4))

        # Test that bottom row is [0, 0, 0, 1]
        expected_bottom = np.array([0.0, 0.0, 0.0, 1.0])
        npt.assert_array_equal(T_inv[3, :], expected_bottom)

        # Test determinant (should be 1/det(original))
        det_original = np.linalg.det(T_combined)
        det_inv = np.linalg.det(T_inv)
        self.assertAlmostEqual(det_inv * det_original, 1.0, places=12)


class TestApplyTToVectors(unittest.TestCase):
    """This class contains methods for testing the apply_T_to_vectors function."""

    def test_position_vector_transformation(self) -> None:
        """Tests transformation of position vectors (is_position=True).

        :return: None
        """
        # Test translation transformation
        translation = np.array([1.0, 2.0, 3.0])
        T_trans = _transformations.generate_trans_T(translation, False)

        position = np.array([5.0, 6.0, 7.0])
        transformed_position = _transformations.apply_T_to_vectors(
            T_trans, position, True
        )

        expected = position + translation
        npt.assert_array_equal(transformed_position, expected)

    def test_direction_vector_transformation(self) -> None:
        """Tests transformation of direction vectors (is_position=False).

        :return: None
        """
        # Test rotation transformation
        angles = np.array([0.0, 0.0, 90.0])
        T_rot = _transformations.generate_rot_T(angles, False, True, "xyz")

        direction = np.array([1.0, 0.0, 0.0])
        transformed_direction = _transformations.apply_T_to_vectors(
            T_rot, direction, False
        )

        expected = np.array([0.0, 1.0, 0.0])
        npt.assert_allclose(transformed_direction, expected, atol=1e-14)

    def test_transformation_consistency(self) -> None:
        """Tests consistency with manual homogeneous coordinate operations.

        :return: None
        """
        # Create transformation
        T = _transformations.generate_rot_T(
            np.array([45.0, 30.0, 60.0]), False, True, "xyz"
        )

        # Test vector
        vector = np.array([1.0, 2.0, 3.0])

        # Using apply_T_to_vectors for position vector
        result_position = _transformations.apply_T_to_vectors(T, vector, True)

        # Manual homogeneous approach for position vector
        homog_vector = np.append(vector, 1.0)
        manual_result_homog = T @ homog_vector
        manual_result_position = manual_result_homog[:3]

        npt.assert_allclose(result_position, manual_result_position, atol=1e-14)

        # Using apply_T_to_vectors for direction vector
        result_direction = _transformations.apply_T_to_vectors(T, vector, False)

        # Manual homogeneous approach for direction vector
        homog_vector_dir = np.append(vector, 0.0)
        manual_result_homog_dir = T @ homog_vector_dir
        manual_result_direction = manual_result_homog_dir[:3]

        npt.assert_allclose(result_direction, manual_result_direction, atol=1e-14)

    def test_various_transformation_types(self) -> None:
        """Tests with different types of transformations.

        :return: None
        """
        test_vector = np.array([1.0, 2.0, 3.0])

        # Translation transformation
        T_trans = _transformations.generate_trans_T(np.array([1.0, 1.0, 1.0]), False)
        result_trans = _transformations.apply_T_to_vectors(T_trans, test_vector, True)
        self.assertEqual(len(result_trans), 3)

        # Rotation transformation
        T_rot = _transformations.generate_rot_T(
            np.array([30.0, 45.0, 60.0]), False, True, "xyz"
        )
        result_rot = _transformations.apply_T_to_vectors(T_rot, test_vector, True)
        self.assertEqual(len(result_rot), 3)

        # Reflection transformation
        T_reflect = _transformations.generate_reflect_T(
            np.array([0.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]), False
        )
        result_reflect = _transformations.apply_T_to_vectors(
            T_reflect, test_vector, True
        )
        self.assertEqual(len(result_reflect), 3)

        # Composed transformation
        T_composed = _transformations.compose_T_act(T_trans, T_rot)
        result_composed = _transformations.apply_T_to_vectors(
            T_composed, test_vector, True
        )
        self.assertEqual(len(result_composed), 3)

    def test_vector_types(self) -> None:
        """Tests with different vector input types and sizes.

        :return: None
        """
        T = _transformations.generate_trans_T(np.array([1.0, 2.0, 3.0]), False)

        # Test with float vector
        float_vector = np.array([1.5, 2.5, 3.5])
        result_float = _transformations.apply_T_to_vectors(T, float_vector, True)
        self.assertEqual(result_float.dtype, np.float64)

        # Test with zero vector
        zero_vector = np.array([0.0, 0.0, 0.0])
        result_zero = _transformations.apply_T_to_vectors(T, zero_vector, True)
        expected_zero = np.array(
            [1.0, 2.0, 3.0]
        )  # Translation applied to zero position
        npt.assert_array_equal(result_zero, expected_zero)

    def test_single_vector_compatibility(self) -> None:
        """Tests that single vector behavior is as expected.

        :return: None
        """
        T = _transformations.generate_rot_T(
            np.array([45.0, 0.0, 0.0]), False, True, "xyz"
        )

        # Test with single vector as (3,) shape
        single_vector = np.array([1.0, 2.0, 3.0])
        result_single = _transformations.apply_T_to_vectors(T, single_vector, True)

        # Should return same shape as input
        self.assertEqual(result_single.shape, (3,))
        self.assertIsInstance(result_single, np.ndarray)

        # Test consistency between is_position=True and is_position=False
        result_position = _transformations.apply_T_to_vectors(T, single_vector, True)
        result_direction = _transformations.apply_T_to_vectors(T, single_vector, False)
        self.assertEqual(len(result_position), 3)
        self.assertEqual(len(result_direction), 3)

    def test_array_of_vectors_transformation(self) -> None:
        """Tests transformation of arrays of vectors.

        :return: None
        """
        # Create translation transformation
        T = _transformations.generate_trans_T(np.array([1.0, 2.0, 3.0]), False)

        # Test with 2D array (multiple vectors)
        vectors_2d = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
        result_2d = _transformations.apply_T_to_vectors(T, vectors_2d, True)

        expected_2d = np.array([[2.0, 2.0, 3.0], [1.0, 3.0, 3.0], [1.0, 2.0, 4.0]])
        npt.assert_array_equal(result_2d, expected_2d)
        self.assertEqual(result_2d.shape, (3, 3))

    def test_higher_dimensional_arrays(self) -> None:
        """Tests transformation of higher dimensional arrays.

        :return: None
        """
        T = _transformations.generate_rot_T(
            np.array([0.0, 0.0, 90.0]), False, True, "xyz"
        )

        # Test with 3D array (2x2x3 array of vectors)
        vectors_3d = np.array(
            [[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], [[0.0, 0.0, 1.0], [1.0, 1.0, 0.0]]]
        )
        result_3d = _transformations.apply_T_to_vectors(T, vectors_3d, False)

        # Z-rotation by 90 degrees: [1,0,0] -> [0,1,0], [0,1,0] -> [-1,0,0]
        expected_3d = np.array(
            [[[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]], [[0.0, 0.0, 1.0], [-1.0, 1.0, 0.0]]]
        )
        npt.assert_allclose(result_3d, expected_3d, atol=1e-14)
        self.assertEqual(result_3d.shape, (2, 2, 3))

    def test_position_vs_direction_arrays(self) -> None:
        """Tests that is_position parameter works correctly with arrays.

        :return: None
        """
        # Translation transformation
        translation = np.array([5.0, 10.0, 15.0])
        T = _transformations.generate_trans_T(translation, False)

        vectors = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])

        # Position vectors should be translated
        result_positions = _transformations.apply_T_to_vectors(T, vectors, True)
        expected_positions = vectors + translation
        npt.assert_array_equal(result_positions, expected_positions)

        # Direction vectors should not be translated (pure translation matrix)
        result_directions = _transformations.apply_T_to_vectors(T, vectors, False)
        npt.assert_array_equal(result_directions, vectors)  # No change expected

    def test_array_input_validation(self) -> None:
        """Tests validation of array inputs.

        :return: None
        """
        T = _transformations.generate_rot_T(
            np.array([30.0, 0.0, 0.0]), False, True, "xyz"
        )

        # Test various valid array shapes
        valid_inputs = [
            np.array([1.0, 2.0, 3.0]),  # Single vector (3,)
            np.array([[1.0, 2.0, 3.0]]),  # Single vector as (1,3)
            np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]),  # Multiple vectors (2,3)
            np.array([[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]]),  # 3D array (1,2,3)
        ]

        for i, vectors in enumerate(valid_inputs):
            with self.subTest(i=i, shape=vectors.shape):
                result = _transformations.apply_T_to_vectors(T, vectors, True)
                self.assertEqual(result.shape, vectors.shape)
                self.assertEqual(result.shape[-1], 3)

    def test_array_consistency_with_single_applications(self) -> None:
        """Tests that array transformation gives same results as individual
        applications.

        :return: None
        """
        # Create a complex transformation
        T = _transformations.compose_T_act(
            _transformations.generate_rot_T(
                np.array([30.0, 45.0, 0.0]), False, True, "xyz"
            ),
            _transformations.generate_trans_T(np.array([1.0, 2.0, 3.0]), False),
        )

        # Test vectors
        test_vectors = np.array(
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 1.0, 1.0]]
        )

        # Transform as array
        array_result = _transformations.apply_T_to_vectors(T, test_vectors, True)

        # Transform individually and compare
        individual_results = []
        for vector in test_vectors:
            individual_result = _transformations.apply_T_to_vectors(T, vector, True)
            individual_results.append(individual_result)
        individual_results_array = np.array(individual_results)

        npt.assert_allclose(array_result, individual_results_array, atol=1e-14)

    def test_edge_cases_arrays(self) -> None:
        """Tests edge cases with array inputs.

        :return: None
        """
        T = _transformations.generate_rot_T(
            np.array([0.0, 0.0, 0.0]), False, True, "xyz"  # Identity rotation
        )

        # Test with empty-like inputs that should still work
        single_zero = np.array([0.0, 0.0, 0.0])
        result_single_zero = _transformations.apply_T_to_vectors(T, single_zero, True)
        npt.assert_array_equal(result_single_zero, single_zero)

        # Test with array of zeros
        zeros_array = np.zeros((3, 3))
        result_zeros_array = _transformations.apply_T_to_vectors(T, zeros_array, True)
        npt.assert_array_equal(result_zeros_array, zeros_array)


class TestRToQuatWxyz(unittest.TestCase):
    """This class contains methods for testing the R_to_quat_wxyz function."""

    def test_identity_rotation(self) -> None:
        """Tests that identity rotation matrix produces identity quaternion.

        :return: None
        """
        R = np.eye(3, dtype=float)
        q = _transformations.R_to_quat_wxyz(R)

        # Identity quaternion is [1, 0, 0, 0]
        expected_q = np.array([1.0, 0.0, 0.0, 0.0])
        npt.assert_allclose(q, expected_q, atol=1e-14)

    def test_90_degree_rotations_about_principal_axes(self) -> None:
        """Tests 90 degree rotations about x, y, and z axes.

        :return: None
        """
        sqrt2_over_2 = np.sqrt(2) / 2

        # 90 degree rotation about x axis
        R_x90 = np.array(
            [[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]], dtype=float
        )
        q_x90 = _transformations.R_to_quat_wxyz(R_x90)
        expected_q_x90 = np.array([sqrt2_over_2, sqrt2_over_2, 0.0, 0.0])
        npt.assert_allclose(q_x90, expected_q_x90, atol=1e-14)

        # 90 degree rotation about y axis
        R_y90 = np.array(
            [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]], dtype=float
        )
        q_y90 = _transformations.R_to_quat_wxyz(R_y90)
        expected_q_y90 = np.array([sqrt2_over_2, 0.0, sqrt2_over_2, 0.0])
        npt.assert_allclose(q_y90, expected_q_y90, atol=1e-14)

        # 90 degree rotation about z axis
        R_z90 = np.array(
            [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], dtype=float
        )
        q_z90 = _transformations.R_to_quat_wxyz(R_z90)
        expected_q_z90 = np.array([sqrt2_over_2, 0.0, 0.0, sqrt2_over_2])
        npt.assert_allclose(q_z90, expected_q_z90, atol=1e-14)

    def test_180_degree_rotations_about_principal_axes(self) -> None:
        """Tests 180 degree rotations about x, y, and z axes.

        :return: None
        """
        # 180 degree rotation about x axis
        R_x180 = np.array(
            [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]], dtype=float
        )
        q_x180 = _transformations.R_to_quat_wxyz(R_x180)
        expected_q_x180 = np.array([0.0, 1.0, 0.0, 0.0])
        npt.assert_allclose(q_x180, expected_q_x180, atol=1e-14)

        # 180 degree rotation about y axis
        R_y180 = np.array(
            [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]], dtype=float
        )
        q_y180 = _transformations.R_to_quat_wxyz(R_y180)
        expected_q_y180 = np.array([0.0, 0.0, 1.0, 0.0])
        npt.assert_allclose(q_y180, expected_q_y180, atol=1e-14)

        # 180 degree rotation about z axis
        R_z180 = np.array(
            [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]], dtype=float
        )
        q_z180 = _transformations.R_to_quat_wxyz(R_z180)
        expected_q_z180 = np.array([0.0, 0.0, 0.0, 1.0])
        npt.assert_allclose(q_z180, expected_q_z180, atol=1e-14)

    def test_unit_quaternion_output(self) -> None:
        """Tests that output quaternion is always a unit quaternion.

        :return: None
        """
        test_angles = [
            np.array([0.0, 0.0, 0.0]),
            np.array([30.0, 0.0, 0.0]),
            np.array([0.0, 45.0, 0.0]),
            np.array([0.0, 0.0, 60.0]),
            np.array([30.0, 45.0, 60.0]),
            np.array([90.0, 0.0, 90.0]),
            np.array([180.0, 0.0, 0.0]),
            np.array([-45.0, -30.0, -60.0]),
        ]

        for angles in test_angles:
            with self.subTest(angles=angles):
                T = _transformations.generate_rot_T(angles, False, True, "xyz")
                R = T[:3, :3]
                q = _transformations.R_to_quat_wxyz(R)

                # Check that quaternion has unit magnitude
                q_mag = float(np.linalg.norm(q))
                self.assertAlmostEqual(q_mag, 1.0, places=14)

    def test_output_shape_and_type(self) -> None:
        """Tests output shape and data type.

        :return: None
        """
        R = np.eye(3, dtype=float)
        q = _transformations.R_to_quat_wxyz(R)

        self.assertEqual(q.shape, (4,))
        self.assertEqual(q.dtype, np.float64)

    def test_roundtrip_with_generate_rot_T(self) -> None:
        """Tests that quaternion correctly represents the rotation by verifying rotation
        of vectors.

        :return: None
        """
        test_angles = [
            np.array([30.0, 0.0, 0.0]),
            np.array([0.0, 45.0, 0.0]),
            np.array([0.0, 0.0, 60.0]),
            np.array([20.0, 35.0, 50.0]),
            np.array([-15.0, 25.0, -40.0]),
        ]

        test_vector = np.array([1.0, 2.0, 3.0])

        for angles in test_angles:
            with self.subTest(angles=angles):
                # Get rotation matrix from generate_rot_T
                T = _transformations.generate_rot_T(angles, False, True, "xyz")
                R = T[:3, :3]

                # Get quaternion
                q = _transformations.R_to_quat_wxyz(R)
                w, x, y, z = q

                # Reconstruct rotation matrix from quaternion
                R_reconstructed = np.array(
                    [
                        [
                            1 - 2 * (y**2 + z**2),
                            2 * (x * y - z * w),
                            2 * (x * z + y * w),
                        ],
                        [
                            2 * (x * y + z * w),
                            1 - 2 * (x**2 + z**2),
                            2 * (y * z - x * w),
                        ],
                        [
                            2 * (x * z - y * w),
                            2 * (y * z + x * w),
                            1 - 2 * (x**2 + y**2),
                        ],
                    ],
                    dtype=float,
                )

                # Both matrices should rotate the test vector the same way
                v_rotated_original = R @ test_vector
                v_rotated_reconstructed = R_reconstructed @ test_vector

                npt.assert_allclose(
                    v_rotated_original, v_rotated_reconstructed, atol=1e-14
                )

    def test_negative_90_degree_rotations(self) -> None:
        """Tests negative 90 degree rotations about principal axes.

        :return: None
        """
        sqrt2_over_2 = np.sqrt(2) / 2

        # -90 degree rotation about x axis
        R_xn90 = np.array(
            [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]], dtype=float
        )
        q_xn90 = _transformations.R_to_quat_wxyz(R_xn90)
        expected_q_xn90 = np.array([sqrt2_over_2, -sqrt2_over_2, 0.0, 0.0])
        npt.assert_allclose(q_xn90, expected_q_xn90, atol=1e-14)

        # -90 degree rotation about y axis
        R_yn90 = np.array(
            [[0.0, 0.0, -1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]], dtype=float
        )
        q_yn90 = _transformations.R_to_quat_wxyz(R_yn90)
        expected_q_yn90 = np.array([sqrt2_over_2, 0.0, -sqrt2_over_2, 0.0])
        npt.assert_allclose(q_yn90, expected_q_yn90, atol=1e-14)

        # -90 degree rotation about z axis
        R_zn90 = np.array(
            [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], dtype=float
        )
        q_zn90 = _transformations.R_to_quat_wxyz(R_zn90)
        expected_q_zn90 = np.array([sqrt2_over_2, 0.0, 0.0, -sqrt2_over_2])
        npt.assert_allclose(q_zn90, expected_q_zn90, atol=1e-14)

    def test_all_rotation_orders(self) -> None:
        """Tests conversion for rotation matrices from all Tait Bryan orders.

        :return: None
        """
        angles = np.array([25.0, 35.0, 45.0])
        valid_orders = ["xyz", "xzy", "yxz", "yzx", "zxy", "zyx"]

        for order in valid_orders:
            with self.subTest(order=order):
                T = _transformations.generate_rot_T(angles, False, True, order)
                R = T[:3, :3]
                q = _transformations.R_to_quat_wxyz(R)

                # Verify unit quaternion
                q_mag = float(np.linalg.norm(q))
                self.assertAlmostEqual(q_mag, 1.0, places=14)

                # Verify quaternion correctly represents the rotation
                w, x, y, z = q
                R_reconstructed = np.array(
                    [
                        [
                            1 - 2 * (y**2 + z**2),
                            2 * (x * y - z * w),
                            2 * (x * z + y * w),
                        ],
                        [
                            2 * (x * y + z * w),
                            1 - 2 * (x**2 + z**2),
                            2 * (y * z - x * w),
                        ],
                        [
                            2 * (x * z - y * w),
                            2 * (y * z + x * w),
                            1 - 2 * (x**2 + y**2),
                        ],
                    ],
                    dtype=float,
                )
                npt.assert_allclose(R, R_reconstructed, atol=1e-14)


class TestRToAnglesIzyx(unittest.TestCase):
    """This class contains methods for testing the R_to_angles_izyx function."""

    def test_identity_rotation(self) -> None:
        """Tests that the identity rotation matrix yields zero angles.

        :return: None
        """
        R = np.eye(3, dtype=float)
        angles = _transformations.R_to_angles_izyx(R)

        expected_angles = np.array([0.0, 0.0, 0.0])
        npt.assert_allclose(angles, expected_angles, atol=1e-14)

    def test_90_degree_rotations_about_x_and_z(self) -> None:
        """Tests +/-90 degree rotations about the x and z axes.

        Rotations about the y axis at +/-90 degrees hit the gimbal lock pole and are
        tested separately.

        :return: None
        """
        cases = [
            ("+90 about x", np.array([90.0, 0.0, 0.0])),
            ("-90 about x", np.array([-90.0, 0.0, 0.0])),
            ("+90 about z", np.array([0.0, 0.0, 90.0])),
            ("-90 about z", np.array([0.0, 0.0, -90.0])),
        ]

        for label, expected_angles in cases:
            with self.subTest(case=label):
                T = _transformations.generate_rot_T(
                    angles=expected_angles,
                    passive=True,
                    intrinsic=True,
                    order="zyx",
                )
                R = T[:3, :3]

                angles = _transformations.R_to_angles_izyx(R)

                npt.assert_allclose(angles, expected_angles, atol=1e-14)

    def test_gimbal_lock_at_positive_pole(self) -> None:
        """Tests behavior at +90 degree pitch (positive gimbal lock pole).

        At gimbal lock, the helper assigns the indeterminate rotation to angleZ and
        zeros angleX, so a pure +90 degree pitch should return [0, 90, 0].

        :return: None
        """
        expected_angles = np.array([0.0, 90.0, 0.0])
        T = _transformations.generate_rot_T(
            angles=expected_angles,
            passive=True,
            intrinsic=True,
            order="zyx",
        )
        R = T[:3, :3]

        angles = _transformations.R_to_angles_izyx(R)

        npt.assert_allclose(angles, expected_angles, atol=1e-14)

    def test_gimbal_lock_at_negative_pole(self) -> None:
        """Tests behavior at -90 degree pitch (negative gimbal lock pole).

        :return: None
        """
        expected_angles = np.array([0.0, -90.0, 0.0])
        T = _transformations.generate_rot_T(
            angles=expected_angles,
            passive=True,
            intrinsic=True,
            order="zyx",
        )
        R = T[:3, :3]

        angles = _transformations.R_to_angles_izyx(R)

        npt.assert_allclose(angles, expected_angles, atol=1e-14)

    def test_round_trip_with_generate_rot_T(self) -> None:
        """Tests that R_to_angles_izyx inverts generate_rot_T for a range of angle
        combinations away from gimbal lock.

        :return: None
        """
        sample_angles = [
            np.array([10.0, 20.0, 30.0]),
            np.array([-15.0, 40.0, -25.0]),
            np.array([45.0, -50.0, 60.0]),
            np.array([-80.0, 80.0, -80.0]),
            np.array([5.0, -85.0, 170.0]),
        ]

        for angles in sample_angles:
            with self.subTest(angles=angles):
                T = _transformations.generate_rot_T(
                    angles=angles,
                    passive=True,
                    intrinsic=True,
                    order="zyx",
                )
                R = T[:3, :3]

                recovered_angles = _transformations.R_to_angles_izyx(R)

                npt.assert_allclose(recovered_angles, angles, atol=1e-13)


class TestAlphaAndBetaFromVInfBP1(unittest.TestCase):
    """This class contains methods for testing the alpha_and_beta_from_vInf_BP1
    function."""

    def test_straight_and_level(self) -> None:
        """Tests that pure forward freestream yields zero alpha and zero beta.

        :return: None
        """
        vCg__E = 10.0
        vInf_BP1__E = np.array([-vCg__E, 0.0, 0.0])

        alpha, beta = _transformations.alpha_and_beta_from_vInf_BP1(vInf_BP1__E, vCg__E)

        self.assertEqual(alpha, 0.0)
        self.assertEqual(beta, 0.0)

    def test_positive_alpha(self) -> None:
        """Tests that freestream with positive nose up component yields positive alpha.

        :return: None
        """
        vCg__E = 10.0
        expected_alpha = 5.0
        alphaRad = np.deg2rad(expected_alpha)
        vInf_BP1__E = np.array(
            [-vCg__E * np.cos(alphaRad), 0.0, -vCg__E * np.sin(alphaRad)]
        )

        alpha, beta = _transformations.alpha_and_beta_from_vInf_BP1(vInf_BP1__E, vCg__E)

        npt.assert_allclose(alpha, expected_alpha, atol=1e-14)
        npt.assert_allclose(beta, 0.0, atol=1e-14)

    def test_negative_alpha(self) -> None:
        """Tests that freestream with positive nose down component yields negative
        alpha.

        :return: None
        """
        vCg__E = 10.0
        expected_alpha = -7.5
        alphaRad = np.deg2rad(expected_alpha)
        vInf_BP1__E = np.array(
            [-vCg__E * np.cos(alphaRad), 0.0, -vCg__E * np.sin(alphaRad)]
        )

        alpha, beta = _transformations.alpha_and_beta_from_vInf_BP1(vInf_BP1__E, vCg__E)

        npt.assert_allclose(alpha, expected_alpha, atol=1e-14)
        npt.assert_allclose(beta, 0.0, atol=1e-14)

    def test_positive_beta(self) -> None:
        """Tests that a freestream with a leftward body-y component (the relative wind
        coming from the right) yields positive beta, per the wind axes convention in
        docs/AXES_POINTS_AND_FRAMES.md.

        :return: None
        """
        vCg__E = 10.0
        expected_beta = 8.0
        betaRad = np.deg2rad(expected_beta)
        vInf_BP1__E = np.array(
            [-vCg__E * np.cos(betaRad), -vCg__E * np.sin(betaRad), 0.0]
        )

        alpha, beta = _transformations.alpha_and_beta_from_vInf_BP1(vInf_BP1__E, vCg__E)

        npt.assert_allclose(alpha, 0.0, atol=1e-14)
        npt.assert_allclose(beta, expected_beta, atol=1e-14)

    def test_negative_beta(self) -> None:
        """Tests that a freestream with a rightward body-y component (the relative wind
        coming from the left) yields negative beta.

        :return: None
        """
        vCg__E = 10.0
        expected_beta = -3.0
        betaRad = np.deg2rad(expected_beta)
        vInf_BP1__E = np.array(
            [-vCg__E * np.cos(betaRad), -vCg__E * np.sin(betaRad), 0.0]
        )

        alpha, beta = _transformations.alpha_and_beta_from_vInf_BP1(vInf_BP1__E, vCg__E)

        npt.assert_allclose(alpha, 0.0, atol=1e-14)
        npt.assert_allclose(beta, expected_beta, atol=1e-14)

    def test_coupled_alpha_and_beta(self) -> None:
        """Tests recovery when both alpha and beta are nonzero, which the single-angle
        tests do not exercise and where an incorrect decomposition order would cross-
        contaminate the two angles.

        The CG velocity in body axes (the negated freestream,
        vCg_BP1__E = -vInf_BP1__E) for the wind axes convention has components
        vCg__E * cos(alpha) * cos(beta), vCg__E * sin(beta), and
        vCg__E * sin(alpha) * cos(beta). Build the freestream for a known alpha and beta
        and confirm both are recovered exactly.

        :return: None
        """
        vCg__E = 10.0
        expected_alpha = 6.0
        expected_beta = -15.0
        alphaRad = np.deg2rad(expected_alpha)
        betaRad = np.deg2rad(expected_beta)
        vCg_BP1__E = vCg__E * np.array(
            [
                np.cos(alphaRad) * np.cos(betaRad),
                np.sin(betaRad),
                np.sin(alphaRad) * np.cos(betaRad),
            ]
        )
        vInf_BP1__E = -vCg_BP1__E

        alpha, beta = _transformations.alpha_and_beta_from_vInf_BP1(vInf_BP1__E, vCg__E)

        npt.assert_allclose(alpha, expected_alpha, atol=1e-13)
        npt.assert_allclose(beta, expected_beta, atol=1e-13)

    def test_backward_flight_returns_positive_180(self) -> None:
        """Tests that exact backward flight yields alpha = 180.0 rather than -180.0,
        which OperatingPoint rejects.

        A two-argument arctangent returns -180.0 degrees when its first argument is a
        negative zero, or a negative value small enough that the result rounds to
        -180.0 in degrees, and its second argument is negative. Both cases arise from
        the free flight state update, so confirm each is wrapped to 180.0.

        :return: None
        """
        vCg__E = 10.0
        vInf_BP1__E_cases = [
            np.array([vCg__E, 0.0, 0.0]),
            np.array([vCg__E, 0.0, -0.0]),
            np.array([vCg__E, 0.0, 1.0e-17]),
        ]

        for vInf_BP1__E in vInf_BP1__E_cases:
            with self.subTest(vInf_BP1__E=vInf_BP1__E):
                alpha, beta = _transformations.alpha_and_beta_from_vInf_BP1(
                    vInf_BP1__E, vCg__E
                )

                self.assertEqual(alpha, 180.0)
                self.assertEqual(beta, 0.0)

                # OperatingPoint must accept the result.
                ps.OperatingPoint(alpha=alpha, beta=beta)

    def test_beta_boundaries_return_zero_alpha(self) -> None:
        """Tests that a freestream along the body y axis yields beta = +/-90.0 and
        alpha = 0.0, regardless of the signs of the zero x and z components.

        Alpha is defined to be 0.0 at these boundaries so that each velocity direction
        corresponds to exactly one pair of alpha and beta. Signed zeros in the
        arctangent's inputs must not pick a different value.

        :return: None
        """
        vCg__E = 10.0
        cases = [
            (np.array([0.0, -vCg__E, 0.0]), 90.0),
            (np.array([-0.0, -vCg__E, -0.0]), 90.0),
            (np.array([-0.0, -vCg__E, 0.0]), 90.0),
            (np.array([0.0, vCg__E, 0.0]), -90.0),
            (np.array([-0.0, vCg__E, -0.0]), -90.0),
        ]

        for vInf_BP1__E, expected_beta in cases:
            with self.subTest(vInf_BP1__E=vInf_BP1__E):
                alpha, beta = _transformations.alpha_and_beta_from_vInf_BP1(
                    vInf_BP1__E, vCg__E
                )

                self.assertEqual(alpha, 0.0)
                self.assertEqual(beta, expected_beta)

                # OperatingPoint must accept the result.
                ps.OperatingPoint(alpha=alpha, beta=beta)

    def test_round_trip_consistent_with_operating_point(self) -> None:
        """Tests that this function exactly inverts the OperatingPoint's alpha and beta
        to freestream mapping, so the two share a single convention.

        The free flight state update derives alpha and beta from the body velocity with
        this function and stores them on a new OperatingPoint, which rebuilds its
        freestream from them. If the two conventions disagree, that round trip corrupts
        the freestream every time step. Build OperatingPoints across a grid of alpha and
        beta, take each one's freestream in body axes, and confirm this function
        recovers the original alpha and beta.

        :return: None
        """
        vCg__E = 13.0
        for alpha_in in [-12.0, -5.0, 0.0, 7.0, 14.0]:
            for beta_in in [-25.0, -8.0, 0.0, 6.0, 20.0]:
                op = ps.OperatingPoint(
                    rho=1.225, vCg__E=vCg__E, alpha=alpha_in, beta=beta_in
                )
                vInf_BP1__E = _transformations.apply_T_to_vectors(
                    op.T_pas_GP1_CgP1_to_BP1_CgP1,
                    op.vInf_GP1__E,
                    is_position=False,
                )

                alpha_out, beta_out = _transformations.alpha_and_beta_from_vInf_BP1(
                    vInf_BP1__E, vCg__E
                )

                npt.assert_allclose(alpha_out, alpha_in, atol=1e-12)
                npt.assert_allclose(beta_out, beta_in, atol=1e-12)

    def test_zero_speed_returns_zero_alpha_and_beta(self) -> None:
        """Tests that zero speed yields 0.0 for both alpha and beta.

        There is no velocity direction for alpha and beta to describe at zero speed, so
        both are defined to be 0.0 there, which matches the only pair that
        OperatingPoint accepts at zero speed.

        :return: None
        """
        vCg__E = 0.0
        vInf_BP1__E = np.array([0.0, 0.0, 0.0])

        alpha, beta = _transformations.alpha_and_beta_from_vInf_BP1(vInf_BP1__E, vCg__E)

        self.assertEqual(alpha, 0.0)
        self.assertEqual(beta, 0.0)

        # OperatingPoint must accept the result.
        ps.OperatingPoint(vCg__E=vCg__E, alpha=alpha, beta=beta)


class TestComputeOffsetRotationAdjustment(unittest.TestCase):
    """Tests for the compute_offset_rotation_adjustment function."""

    def test_identity_rotation(self) -> None:
        """Identity rotation should produce zero adjustment."""
        R = np.eye(3)
        offset = np.array([1.0, 2.0, 3.0])

        adjustment = _transformations.compute_offset_rotation_adjustment(R, offset)

        npt.assert_allclose(adjustment, np.zeros(3), atol=1e-14)

    def test_zero_offset(self) -> None:
        """Zero offset should always produce zero adjustment."""
        R = np.eye(3)
        offset = np.zeros(3)

        adjustment = _transformations.compute_offset_rotation_adjustment(R, offset)

        npt.assert_allclose(adjustment, np.zeros(3), atol=1e-14)

    def test_known_rotation(self) -> None:
        """Test adjustment for a known rotation (90 deg about z axis)."""
        angles = np.array([0.0, 0.0, 90.0])

        rot_T = _transformations.generate_rot_T(
            angles, passive=False, intrinsic=True, order="xyz"
        )
        R = rot_T[:3, :3]

        offset = np.array([1.0, 0.0, 0.0])

        adjustment = _transformations.compute_offset_rotation_adjustment(R, offset)

        expected = (np.eye(3) - R) @ offset

        npt.assert_allclose(adjustment, expected, atol=1e-14)
