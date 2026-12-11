"""

TargetSelector abstract class.

Consult the following papers for more detailed information:

  https://ui.adsabs.harvard.edu/abs/2012SPIE.8450E..17F
  https://ui.adsabs.harvard.edu/abs/2014SPIE.9151E..1YF
  https://ui.adsabs.harvard.edu/abs/2016arXiv160801075T
  https://ui.adsabs.harvard.edu/abs/2018SPIE10707E..28Y
  https://ui.adsabs.harvard.edu/abs/2018SPIE10702E..1CT

"""

from abc import ABC, abstractmethod

import numpy as np
from scipy.spatial import KDTree

from ics.cobraCharmer import targetValidation
from .TargetGroup import TargetGroup


class TargetSelector(ABC):
    """Abstract class used to select optimal targets for a given PFI bench.

    """

    def __init__(self, bench, targets):
        """Constructs a new TargetSelector instance.

        Parameters
        ----------
        bench: object
            The PFI bench instance.
        targets: object
            The TargetGroup instance.

        Returns
        -------
        object
            The TargetSelector instance.

        """
        # Save the bench and the targets
        self.bench = bench
        self.targets = targets

        # Construct a KD tree
        self.kdTree = self.constructKDTree()

        # Define some internal variables that will be used by the
        # calculateAccessibleTargets and selectTargets methods
        self.accessibleTargetIndices = None
        self.accessibleTargetDistances = None
        self.accessibleTargetElbows = None
        self.accessibleTargetPriorities = None
        self.assignedTargetIndices = None

    @abstractmethod
    def calculateAccessibleTargets(self, maximumDistance=np.inf,
                                   safetyMargin=0, brokenCobrasMargin=0,
                                   fiducialsAvoidDistance=0,
                                   avoidFiducials=True):
        """Calculates the targets that each cobra can reach.

        This method should always be run before the selecTargets method.

        Parameters
        ----------
        maximumDistance: float, optional
            The maximum radial distance allowed between the targets and the
            cobra centers. Default is no limit (the maximum radius that the
            cobra can reach).
        safetyMargin: float, optional
            Safety margin in mm added to Rmin and subtracted from Rmax to take
            into account possible effects that could change the effective cobra
            patrol area. Default is 0.
        brokenCobrasMargin: float, optional
            Safety margin to avoid possible collions with broken cobras for
            which we don't know their exact position. Sources falling at a
            distance to the broken cobras smaller than
            brokenCobrasMargin * brokenCobrasRmax will not be selected.
            Default is 0.
        fiducialsAvoidDistance: float, optional
            The distance in mm to use to avoid collisions with the fiducial
            fibers. Default is 0, which means that targets will not be
            invalidated based on their distance to the fiducials.
        avoidFiducials: bool, optional
            Excludes targets that could interfere with fiducial fibers. Default
            is True.

        """
        pass

    @abstractmethod
    def selectTargets(self):
        """Selects a single target for each cobra.

        This method should always be run after the calculateAccessibleTargets
        method.

        """
        pass

    def run(self, maximumDistance=np.inf, safetyMargin=0, brokenCobrasMargin=0,
            fiducialsAvoidDistance=0, avoidFiducials=True):
        """Runs the whole target selection process assigning a single target to
        each cobra in the bench.

        Parameters
        ----------
        maximumDistance: float, optional
            The maximum radial distance allowed between the targets and the
            cobra centers. Default is no limit (the maximum radius that the
            cobra can reach).
        safetyMargin: float, optional
            Safety margin in mm added to Rmin and subtracted from Rmax to take
            into account possible effects that could change the effective cobra
            patrol area. Default is 0.
        brokenCobrasMargin: float, optional
            Safety margin to avoid possible collions with broken cobras for
            which we don't know their exact position. Sources falling at a
            distance to the broken cobras smaller than
            brokenCobrasMargin * brokenCobrasRmax will not be selected.
            Default is 0.
        fiducialsAvoidDistance: float, optional
            The distance in mm to use to avoid collisions with the fiducial
            fibers. Default is 0, which means that targets will not be
            invalidated based on their distance to the fiducials.
        avoidFiducials: bool, optional
            Excludes targets that could interfere with fiducial fibers. Default
            is True.

        """
        # Obtain the accessible targets for each cobra
        self.calculateAccessibleTargets(
            maximumDistance, safetyMargin, brokenCobrasMargin,
            fiducialsAvoidDistance, avoidFiducials)

        # Select a single target for each cobra
        self.selectTargets()

    def constructKDTree(self, leafSize=None):
        """Constructs a K-dimensional tree using the target positions.

        The KD tree will then be used for the target-to-cobra distance
        calculations. The KD tree method starts to be efficient compared to
        brute force for target-to-cobra densities above 50.

        Parameters
        ----------
        leafSize: float, optional
            The KD tree leaf size. If None, an optimal leaf size value will be
            used. Default is None.

        Returns
        -------
        object
            K-dimensional tree constructed using the target positions.

        """
        # Calculate the KD tree leaf size if it is not provided
        if leafSize is None:
            leafSize = 3 * self.targets.nTargets // self.bench.cobras.nCobras
            leafSize = max(2, leafSize)

        # Return the KD tree
        return KDTree(
            np.column_stack(
                (self.targets.positions.real, self.targets.positions.imag)),
            leafsize=leafSize)

    def _getTargetsInsidePatrolArea(self, cobraIndex, maximumDistance=np.inf,
                                    safetyMargin=0, candidates=None):
        """Calculates the targets that fall inside a given cobra patrol area.

        This method doesn't consider if the cobra is broken or not.

        Parameters
        ----------
        cobraIndex: int
            The cobra index.
        maximumDistance: float, optional
            The maximum radial distance allowed between the targets and the
            cobra center. Default is no limit (the maximum radius that the
            cobra can reach).
        safetyMargin: float, optional
            Safety margin in mm added to Rmin and subtracted from Rmax to take
            into account possible effects that could change the effective cobra
            patrol area. Default is 0.
        candidates: list, optional
            Indices of the targets within the cobra maximum radius, in the
            order a KD tree query returns them. If None, the KD tree is
            queried here. Default is None.

        Returns
        -------
        tuple
            A python tuple with the indices, positions and distances of the
            targets that fall inside the cobra patrol area. The arrays are
            ordered by their distance to the cobra center (closer targets
            appear first).

        """
        # Get the cobra center and the patrol area limits
        cobraCenter = self.bench.cobras.centers[cobraIndex]
        rMin, rMax = targetValidation.applySafetyMargin(
            self.bench.cobras.rMin[cobraIndex],
            self.bench.cobras.rMax[cobraIndex],
            safetyMargin, maximumDistance=maximumDistance)

        # Get all the targets that the cobra can reach. Remember to
        # remove any possible NULL targets that might exist
        if candidates is None:
            candidates = self.kdTree.query_ball_point(
                [cobraCenter.real, cobraCenter.imag], rMax)

        indices = np.array(candidates, dtype=int)
        positions = self.targets.positions[indices]
        distances = np.abs(cobraCenter - positions)
        validTargets = np.logical_and(
            self.targets.notNull[indices], distances > rMin)
        indices = indices[validTargets]
        positions = positions[validTargets]
        distances = distances[validTargets]

        # Sort the targets by their distance to the cobra center
        sortedIndices = distances.argsort()
        indices = indices[sortedIndices]
        positions = positions[sortedIndices]
        distances = distances[sortedIndices]

        return indices, positions, distances

    def _calculateAccessibleTargets(self, maximumDistance, safetyMargin,
                                    brokenCobrasMargin, fiducialsAvoidDistance,
                                    avoidFiducials, orderRandomly=False,
                                    orderByPriority=False):
        """Calculates the targets that each cobra can reach.

        By default accessible targets are ordered by their distance to the cobra
        center, unless orderRandomly or orderByPriority are set to True.

        Parameters
        ----------
        maximumDistance: float
            The maximum radial distance allowed between the targets and the
            cobra centers.
        safetyMargin: float
            Safety margin in mm added to Rmin and subtracted from Rmax to take
            into account possible effects that could change the effective cobra
            patrol area.
        brokenCobrasMargin: float
            Safety margin to avoid possible collions with broken cobras for
            which we don't know their exact position. Sources falling at a
            distance to the broken cobras smaller than
            brokenCobrasMargin * brokenCobrasRmax will not be selected.
        fiducialsAvoidDistance: float
            The distance in mm to use to avoid collisions with the fiducial
            fibers.
        avoidFiducials: bool
            Excludes targets that could interfere with fiducial fibers.
        orderRandomly: bool
            If True, accessible targets will be ordered randomly. Default is
            False, which means that the targets will be ordered by their
            distance to the cobra center.
        orderByPriority: bool
            If True, accessible targets will be ordered by their priority.
            Default is False, which means that the targets will be ordered
            by their distance to the cobra center.

        """
        # Extract some useful information
        nCobras = self.bench.cobras.nCobras
        blackDotsPositions = self.bench.blackDots.centers
        blackDotsRadius = self.bench.blackDots.radius
        brokenCobrasCenters = self.bench.cobras.centers[
            ~self.bench.cobras.isGood]
        brokenCobrasRmax = self.bench.cobras.rMax[~self.bench.cobras.isGood]
        brokenCobrasLinkRadius = self.bench.cobras.linkRadius[
            ~self.bench.cobras.isGood]
        fiducials = self.bench.fiducials
        fiducialPositions = (
            fiducials["x_mm"] + 1j * fiducials["y_mm"]).to_numpy()
        fiducialPositions = fiducialPositions[np.isfinite(fiducialPositions)]
        hasBadCobrasPositions = np.isfinite(
            self.bench.cobras.badCobrasPositions)
        badCobrasPositions = self.bench.cobras.badCobrasPositions[
            hasBadCobrasPositions]
        badCobrasLinkRadius = self.bench.cobras.linkRadius[
            hasBadCobrasPositions]

        # Invalidate targets falling inside the black dots or too close to
        # fiducial fibers. This doesn't depend on the cobra, so it is checked
        # only once for each target
        validPositions = self._outsideCircles(
            self.targets.positions, blackDotsPositions, blackDotsRadius)
        validPositions &= self._outsideCircles(
            self.targets.positions, fiducialPositions, fiducialsAvoidDistance)

        # Get the targets within reach of every cobra with a single KD tree
        # query. With return_sorted=False each list comes in the same order as
        # in a query for that cobra alone
        _, rMax = targetValidation.applySafetyMargin(
            self.bench.cobras.rMin, self.bench.cobras.rMax, safetyMargin,
            maximumDistance=maximumDistance)
        cobraCenters = self.bench.cobras.centers
        candidates = self.kdTree.query_ball_point(
            np.column_stack((cobraCenters.real, cobraCenters.imag)), rMax,
            return_sorted=False)

        # Obtain the cobra-target associations
        noTargets = (
            np.array([], dtype=int),
            np.array([], dtype=complex),
            np.array([], dtype=float))
        associations = [(i, *noTargets) for i in range(nCobras)]
        targetsPerCobra = np.zeros(nCobras, dtype=int)

        for i in range(nCobras):
            # Broken cobras and cobras without targets in reach get nothing
            if not self.bench.cobras.isGood[i] or len(candidates[i]) == 0:
                continue

            # Get the cobra link radius
            cobraLinkRadius = self.bench.cobras.linkRadius[i]

            # Get the targets that fall inside the cobra patrol area
            indices, positions, distances = self._getTargetsInsidePatrolArea(
                i, maximumDistance, safetyMargin, candidates[i])
            validTargets = validPositions[indices]

            # Invalidate targets falling inside the broken cobras patrol areas
            brokenCobrasAvoidDistance =  (
                brokenCobrasRmax + brokenCobrasLinkRadius + cobraLinkRadius)
            brokenCobrasDistances = np.abs(
                positions[:, np.newaxis] - brokenCobrasCenters)
            validTargets &= np.all(brokenCobrasDistances >
                brokenCobrasMargin * brokenCobrasAvoidDistance, axis=1)

            # Invalidate targets falling too close to bad cobras positions
            badCobrasAvoidDistance = badCobrasLinkRadius + cobraLinkRadius
            badCobrasDistances = np.abs(
                positions[:, np.newaxis] - badCobrasPositions)
            validTargets &= np.all(
                badCobrasDistances > badCobrasAvoidDistance, axis=1)

            # Save the cobra-target association information
            associations[i] = (
                i, indices[validTargets], positions[validTargets],
                distances[validTargets])
            targetsPerCobra[i] = validTargets.sum()

        # Create the accessible target arrays
        maxTargetsPerCobra = targetsPerCobra.max()
        arrayShape = (nCobras, maxTargetsPerCobra)
        self.accessibleTargetIndices = np.full(
            arrayShape, TargetGroup.NULL_TARGET_INDEX)
        self.accessibleTargetDistances = np.zeros(arrayShape)
        self.accessibleTargetElbows = np.zeros(arrayShape, dtype=complex)
        self.accessibleTargetPriorities = np.zeros(arrayShape)

        # Calculate the elbow positions by groups of cobras with the same number
        # of accessible targets
        targetPositions = [positions for _, _, positions, _ in associations]

        for nTargets in np.unique(targetsPerCobra[targetsPerCobra > 0]):
            # calculateElbowPositions takes positions for the whole fleet and
            # selects the group rows, so the other rows are left as NaN
            cobraIndices = np.flatnonzero(targetsPerCobra == nTargets)
            positions = np.full((nCobras, nTargets), np.nan, dtype=complex)
            positions[cobraIndices] = [targetPositions[i] for i in cobraIndices]
            elbows = self.bench.cobras.calculateElbowPositions(
                positions, indices=cobraIndices)
            self.accessibleTargetElbows[cobraIndices, :nTargets] = elbows

        # Fill the arrays with the cobra-target association information
        for i, indices, positions, distances in associations:
            # Get the total number of accessible targets for this cobra
            nTargets = len(indices)

            # Move to the next cobra if this one has no accessible targets
            if nTargets == 0:
                continue

            # Copy in the precomputed elbow positions at the target positions
            elbows = self.accessibleTargetElbows[i, :nTargets]

            # Get the target priorities
            priorities = self.targets.priorities[indices]

            # Check if we need to order the accessible targets randomly
            if orderRandomly or orderByPriority:
                # Randomize the targets order to remove the distance order
                randomOrder = np.random.permutation(nTargets)
                indices = indices[randomOrder]
                distances = distances[randomOrder]
                elbows = elbows[randomOrder]
                priorities = priorities[randomOrder]

            # Check if we need to order the accessible targets by their priority
            if orderByPriority:
                # Order the targets by their priority
                priorityOrder = np.argsort(priorities)[::-1]
                indices = indices[priorityOrder]
                distances = distances[priorityOrder]
                elbows = elbows[priorityOrder]
                priorities = priorities[priorityOrder]

            # Fill the arrays
            self.accessibleTargetIndices[i, :nTargets] = indices
            self.accessibleTargetDistances[i, :nTargets] = distances
            self.accessibleTargetElbows[i, :nTargets] = elbows
            self.accessibleTargetPriorities[i, :nTargets] = priorities

        # Return if there is no need to check for fiducials interference
        if not avoidFiducials:
            return

        # Detect those targets interferering with fiducial fibers
        cobraCoach = self.bench.cobras.cobraCoach
        fiducialInterferences = np.full(arrayShape, False)

        fidAvoidance = targetValidation.loadFidAvoidance()

        for i in range(maxTargetsPerCobra):
            targetIndices = self.accessibleTargetIndices[:, i]
            validTargets = targetIndices != TargetGroup.NULL_TARGET_INDEX

            positions = np.full(nCobras, np.nan + 0j)
            positions[validTargets] = self.targets.positions[
                targetIndices[validTargets]]

            # One implementation of the fiducial geometry, shared with fps at move
            # time (INSTRM-2978).  It takes and returns (nCobras,) and reads NaN as
            # "no target", so there is no subsetting to goodIdx, no padding of
            # unassigned cobras, and no mapping indices back onto the fleet.
            fiducialInterferences[:, i] = targetValidation.fiducialInterference(
                cobraCoach.calibModel, positions, fidAvoidance)

        # Remove the targets that interfer with the fiducial fibers
        maxTargetsPerCobra = 0

        for i in range(nCobras):
            # Get the valid targets for this cobra
            validTargets = (
                self.accessibleTargetIndices[i] != TargetGroup.NULL_TARGET_INDEX)
            validTargets &= ~fiducialInterferences[i]
            nValidTargets = validTargets.sum()
            maxTargetsPerCobra = max(maxTargetsPerCobra, nValidTargets)

            # Move the valid targets to the first positions of the arrays
            self.accessibleTargetIndices[i, :nValidTargets] = self.accessibleTargetIndices[i, validTargets]
            self.accessibleTargetIndices[i, nValidTargets:] = TargetGroup.NULL_TARGET_INDEX
            self.accessibleTargetDistances[i, :nValidTargets] = self.accessibleTargetDistances[i, validTargets]
            self.accessibleTargetDistances[i, nValidTargets:] = 0
            self.accessibleTargetElbows[i, :nValidTargets] = self.accessibleTargetElbows[i, validTargets]
            self.accessibleTargetElbows[i, nValidTargets:] = 0
            self.accessibleTargetPriorities[i, :nValidTargets] = self.accessibleTargetPriorities[i, validTargets]
            self.accessibleTargetPriorities[i, nValidTargets:] = 0

        # Remove empty columns in the accessible target arrays
        self.accessibleTargetIndices = self.accessibleTargetIndices[:, :maxTargetsPerCobra]
        self.accessibleTargetDistances = self.accessibleTargetDistances[:, :maxTargetsPerCobra]
        self.accessibleTargetElbows = self.accessibleTargetElbows[:, :maxTargetsPerCobra]
        self.accessibleTargetPriorities = self.accessibleTargetPriorities[:, :maxTargetsPerCobra]

    @staticmethod
    def _outsideCircles(points, centers, radii):
        """Checks which points fall outside all the given circles.

        Gives the same result as
        np.all(np.abs(points[:, np.newaxis] - centers) > radii, axis=1),
        but each point is only compared with the circles near it.

        Parameters
        ----------
        points: object
            A complex numpy array with the point coordinates.
        centers: object
            A complex numpy array with the circle centers.
        radii: object
            The circle radii. A scalar or an array with the centers shape.

        Returns
        -------
        object
            A boolean numpy array, True for the points outside all circles.

        """
        # Return if there are no points or no circles to check
        isOutside = np.full(len(points), True)

        if len(points) == 0 or len(centers) == 0:
            return isOutside

        # Make sure radii has the same shape as centers
        radii = np.broadcast_to(radii, centers.shape)

        # Get the nearby circles for each point using a KD tree and the maximum
        # circle radius. Search slightly beyond that radius, so that rounding
        # in the KD tree distances cannot miss a circle
        circlesKdTree = KDTree(np.column_stack((centers.real, centers.imag)))
        nearbyCirclesIndices = circlesKdTree.query_ball_point(
            np.column_stack((points.real, points.imag)),
            radii.max() * (1 + 1e-9))

        # Check which points are outside all circles
        for i, circleIndices in enumerate(nearbyCirclesIndices):
            if len(circleIndices) > 0:
                isOutside[i] = np.all(
                    np.abs(points[i] - centers[circleIndices]) > radii[circleIndices])

        return isOutside

    def getAccessibleTargetsInformation(self, cobraIndex):
        """Returns the indices, distances to the cobra center and cobra elbow
        positions for those targets that can be accessed by the given cobra.

        This method should not be run before the calculateAccessibleTargets
        method.

        Returns
        -------
        tuple
            A python tuple with the indices, distances to the cobra centers and
            cobra elbow positions for those targets that can be accessed by the
            cobra. The arrays are ordered by the target distance to the cobra
            center (closer targets appear first).

        """
        # Get the cobra accessible targets information
        indices = self.accessibleTargetIndices[cobraIndex]
        distances = self.accessibleTargetDistances[cobraIndex]
        elbows = self.accessibleTargetElbows[cobraIndex]

        # Return only the valid targets
        notNull = indices != TargetGroup.NULL_TARGET_INDEX

        return indices[notNull], distances[notNull], elbows[notNull]

    def getSelectedTargets(self):
        """Returns a new target group with the selected target for each cobra.

        This method should not be run before the selecTargets method.

        Returns
        -------
        object
            A new target group instance with the selected target for each cobra.

        """
        return self.targets.select(self.assignedTargetIndices)
