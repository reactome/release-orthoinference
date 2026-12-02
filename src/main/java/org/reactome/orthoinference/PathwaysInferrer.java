package org.reactome.orthoinference;

import java.util.*;
import java.util.stream.Collectors;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

import org.gk.model.ReactomeJavaConstants;
import org.reactome.curation.model.SimpleInstance;
import org.springframework.stereotype.Component;

@Component
public class PathwaysInferrer {

	private static final Logger logger = LogManager.getLogger();

	private ConfigProperties configProperties;
	private StableIdentifierGenerator stableIdentifierGenerator;
	private InstanceUtilities instanceUtilities;
	private CuratorToolAPI curatorToolAPI;

	private static List<SimpleInstance> updatedInferrableHumanEvents = new ArrayList<>();
	private static Map<Long, SimpleInstance> sourceInstanceToInferredInstance = new HashMap<>();

	public PathwaysInferrer(
		ConfigProperties configProperties,
		StableIdentifierGenerator stableIdentifierGenerator,
		InstanceUtilities instanceUtilities,
		CuratorToolAPI curatorToolAPI
	) {
		this.configProperties = configProperties;
		this.stableIdentifierGenerator = stableIdentifierGenerator;
		this.instanceUtilities = instanceUtilities;
		this.curatorToolAPI = curatorToolAPI;
	}

	// This class populates species pathways with the instances that have been inferred.
	// This was copied heavily from the Perl, so my explanations are a little sparse here.
	//
	// Human reactions whose counterpart in the species was curated by hand are given in
	// manuallyInferredHumanReactionLikeEvents. Their pathways are inferred and the curated reactions are added to them
	// and linked as preceding events of the inferred events, but the curated reactions themselves are not changed: they
	// are kept out of updatedInferrableHumanEvents, the events whose inferred counterparts are given preceding events.
	public void inferPathways(List<SimpleInstance> inferrableHumanReactionLikeEvents,
							  List<SimpleInstance> manuallyInferredHumanReactionLikeEvents) throws Exception {
		//diseasePathwayInst = getDiseaseInstance();

		logger.info("Beginning Pathway inference");
		updatedInferrableHumanEvents.addAll(inferrableHumanReactionLikeEvents);

		// First, go through each of the inferred RlE instances and generate the entire pathway hierarchy it is
		// associated with. Inferred Reactions are not added to the Pathway at this point. This includes the immediate
		// Pathway, but also all parent pathways up to its TopLevelPathway.
		logger.info("Building inferred Pathway hierarchies");
		Set<Long> seenPathwayHierarchy = new HashSet<>();
		List<SimpleInstance> humanReactionLikeEvents = new ArrayList<>(inferrableHumanReactionLikeEvents);
		humanReactionLikeEvents.addAll(manuallyInferredHumanReactionLikeEvents);
		for (SimpleInstance humanReactionLikeEvent : humanReactionLikeEvents) {
			logger.info("Building inferred pathways for RlE: " + humanReactionLikeEvent);
			if (!seenPathwayHierarchy.contains(humanReactionLikeEvent.getDbId())) {
				createInferredPathwayHierarchy(humanReactionLikeEvent);
				seenPathwayHierarchy.add(humanReactionLikeEvent.getDbId());
			} else {
				logger.info("Inferred pathways already exist for RlE");
			}
		}
		logger.info("Finished building inferred Pathway hierarchies");
		// The figures are totals for the whole run so far; the previous log gives this step's share.
		curatorToolAPI.logCallStats("Pathway hierarchies built");

		// After generating the inferred Pathways hierarchys, the associated inferred Events (RlEs & Pathways) need
		// to be added to them.
		logger.info("Populating inferred Pathways with inferred Events");
		addInferredEventsToInferredPathways();
		logger.info("Finished populating inferred Pathways with inferred Events");
		curatorToolAPI.logCallStats("Inferred Pathways populated");

		//TODO: LOG starting HERE

		// Connect preceding events to RlEs, if they have any in the source species.
		logger.info("Adding preceding events to inferred Events");
		inferPrecedingEvents();
		logger.info("Finished adding preceding events to inferred Events");
		curatorToolAPI.logCallStats("Preceding events added");

		// Any source species Events (Pathway or RlEs) that were modified during Pathway inference are updated with a
		// 'modified' instance edit.
		//updateModifiedAttributeIfNecessary();
	}

	@SuppressWarnings("unchecked")
	// This generates the inferred Pathway of an inferred RlE. It iterates, inferring parent Pathways until reaching
	// the TopLevelPathway.  Inferred Reactions are not added to the Pathway at this step.
	private void createInferredPathwayHierarchy(SimpleInstance humanEvent) throws Exception {
		List<SimpleInstance> humanPathwayReferralInstances = getUtils().getParentPathways(humanEvent);

		if (humanPathwayReferralInstances.isEmpty()) {
			logger.info("Top Level Pathway inferred: " + humanEvent);
			return;
		}

		for (SimpleInstance humanPathwayReferralShell : humanPathwayReferralInstances) {
			SimpleInstance humanPathwayReferralInstance = curatorToolAPI.inflate(humanPathwayReferralShell);
			if (humanPathwayReferralInstance == null) {
				throw new IllegalStateException("No Pathway found for db id " + humanPathwayReferralShell.getDbId() +
					" (" + humanPathwayReferralShell.getDisplayName() + ") referring to " + humanEvent + " via hasEvent");
			}
			logger.info("Generating inferred Pathway: " + humanPathwayReferralInstance);
			// Pathways that have been inferred already are skipped, as are Pathways that are only children of the
			// Disease TopLevelPathway.
			if (hasNotBeenInferred(humanPathwayReferralInstance) &&
				!getUtils().onlyInDiseasePathway(humanPathwayReferralInstance)) {

				inferPathway(humanPathwayReferralInstance);
			}
			createInferredPathwayHierarchy(humanPathwayReferralInstance);
		}
	}

	private boolean hasNotBeenInferred(SimpleInstance sourcePathwayReferralInst) {
		return sourceInstanceToInferredInstance.get(sourcePathwayReferralInst.getDbId()) == null;
	}

	private void inferPathway(SimpleInstance humanPathway) throws Exception {
//		if (humanPathway.(ReactomeJavaConstants.ReactionlikeEvent)) {
//			logger.warn(humanPathway + " is a ReactionLikeEvent, which is unexpected -- refer to infer_events.pl");
//		}

		SimpleInstance inferredPathway = getUtils().createNewInferredGKInstance(humanPathway);
		inferredPathway.setAttribute(
			ReactomeJavaConstants.name, humanPathway.getAttribute(ReactomeJavaConstants.name));
		inferredPathway.setAttribute(ReactomeJavaConstants.summation, getUtils().getSummationInstance());
		//if (inferredPathway.getSchemClass().isValidAttribute(ReactomeJavaConstants.releaseDate)) {
			inferredPathway.setAttribute(ReactomeJavaConstants.releaseDate, getConfigProperties().getDateOfRelease());
		//}
		inferredPathway.setAttribute(ReactomeJavaConstants.inferredFrom, humanPathway);
		inferredPathway.setAttribute(ReactomeJavaConstants.evidenceType, getUtils().getEvidenceType());
		inferredPathway.setAttribute(ReactomeJavaConstants.goBiologicalProcess,
			humanPathway.getAttribute(ReactomeJavaConstants.goBiologicalProcess));

		// No orthologousEvent pointing back at the human Pathway: in the graph model an Event's orthologousEvent is an
		// outgoing inferredTo, so it would add a mouse-to-human inferredTo that inferred Pathways have never had. The
		// inferredFrom above is the human Pathway's orthologousEvent link to this one.

		inferredPathway.setDisplayName(humanPathway.getDisplayName());
		sourceInstanceToInferredInstance.put(humanPathway.getDbId(), inferredPathway);
		SimpleInstance orthoStableIdentifierInst = stableIdentifierGenerator
			.generateOrthologousStableId(inferredPathway, humanPathway);
		inferredPathway.setAttribute(ReactomeJavaConstants.stableIdentifier, orthoStableIdentifierInst);
		inferredPathway = curatorToolAPI.commit(inferredPathway);

		// The human Pathway's orthologousEvent link to the inferred Pathway is the inferred Pathway's inferredFrom,
		// stored by the commit above, so the human Pathway is not committed again -- a full rewrite of a Pathway
		// with all its relationships, which cost about 0.3 s for each of a mouse run's 1821 inferred Pathways. Added
		// rather than set, so the orthologous events already inferred for other species are kept.
		getUtils().addValueStoredByInferredFrom(humanPathway, inferredPathway, ReactomeJavaConstants.orthologousEvent);

		//TODO: At this point, sourcePathwayReferralInst is always a Pathway.
		// Perhaps move to its own data structure? Holdout from Perl...
		updatedInferrableHumanEvents.add(humanPathway);
	}

	// This populates the hasEvent slot of all inferred Pathways that were just generated with corresponding inferred
	// reactions
	private void addInferredEventsToInferredPathways() throws Exception {
		Set<Long> seenInferredPathway = new HashSet<>();
		for (SimpleInstance humanPathwayInst : getPathways(updatedInferrableHumanEvents)) {
			if (seenInferredPathway.contains(humanPathwayInst.getDbId())) {
				logger.info("Inferred Pathway has already been populated with inferred Events");
				continue;
			}

			SimpleInstance inferredPathwayInst = sourceInstanceToInferredInstance.get(humanPathwayInst.getDbId());
			List<SimpleInstance> inferredEventInstances = getInferredEventInstances(humanPathwayInst);
			if (!isPathway(inferredPathwayInst)) {
				logger.info(humanPathwayInst + " and " +
					sourceInstanceToInferredInstance.get(humanPathwayInst.getDbId()) + " have different classes " +
					"(likely connected via manual inference");
				continue;
			}

			// Add inferred Events to an up-to-date copy of the inferred Pathway and commit them together. The copy
			// held in the map is stale after the commit, so it is replaced with a fresh one.
			logger.info("Adding " + inferredEventInstances.size() + " inferred Event(s) to " +
				"inferred Pathway: " + inferredPathwayInst);
			SimpleInstance currentInferredPathwayInst = curatorToolAPI.refresh(inferredPathwayInst);
			for (SimpleInstance infEventInst : inferredEventInstances) {
				currentInferredPathwayInst = getUtils().addAttributeValueIfNecessary(
					currentInferredPathwayInst, infEventInst, ReactomeJavaConstants.hasEvent);
			}
			curatorToolAPI.commit(currentInferredPathwayInst);
			sourceInstanceToInferredInstance.put(humanPathwayInst.getDbId(), curatorToolAPI.refresh(currentInferredPathwayInst));

			seenInferredPathway.add(humanPathwayInst.getDbId());
		}
	}

	// Collect inferred Events associated with source Event
	private List<SimpleInstance> getInferredEventInstances(SimpleInstance humanPathwayInst) {
		List<SimpleInstance> inferredEventInstances = new ArrayList<>();
		for (SimpleInstance eventInst :
			getUtils().getAttributeValues(humanPathwayInst, ReactomeJavaConstants.hasEvent)) {
			if (sourceInstanceToInferredInstance.get(eventInst.getDbId()) != null) {
				inferredEventInstances.add(sourceInstanceToInferredInstance.get(eventInst.getDbId()));
			}
		}
		return inferredEventInstances;
	}


	private void inferPrecedingEvents() throws Exception {
		Set<Long> seenPrecedingEvent = new HashSet<>();
		for (SimpleInstance inferrableEventInst : updatedInferrableHumanEvents) {
			if (!seenPrecedingEvent.contains(inferrableEventInst.getDbId())) {
				if (inferrableEventInst.getAttribute(ReactomeJavaConstants.precedingEvent)!= null) {
					logger.info("Adding preceding event to " + inferrableEventInst);
					List<SimpleInstance> precedingEventInstances = new ArrayList<>();
					// Find all preceding events for source instance that have an inferred counterpart
					for (SimpleInstance precedingEventInst :
						instanceUtilities.getAttributeValues(inferrableEventInst, ReactomeJavaConstants.precedingEvent)) {
						if (sourceInstanceToInferredInstance.get(precedingEventInst.getDbId()) != null) {
							precedingEventInstances.add(sourceInstanceToInferredInstance.get(precedingEventInst.getDbId()));
						}
					}
					// The inferred instance may have been committed since it was put in the map, so an up-to-date
					// copy is checked and added to.
					SimpleInstance inferredEventInst =
						curatorToolAPI.refresh(sourceInstanceToInferredInstance.get(inferrableEventInst.getDbId()));
					Set<String> inferredPrecedingEvents = new HashSet<>();
					// Find any inferred preceding events that already exist for the inferred instance
					// (don't want to add any redundant preceding events)
					for (SimpleInstance precedingEventInst :
						instanceUtilities.getAttributeValues(inferredEventInst, ReactomeJavaConstants.precedingEvent)) {
						inferredPrecedingEvents.add(precedingEventInst.getDbId().toString());
					}
					List<SimpleInstance> updatedPrecedingEventInstances = new ArrayList<>();
					// Find existing preceding events that haven't already been attached to the inferred instance
					for (SimpleInstance precedingEventInst : precedingEventInstances) {
						if (!inferredPrecedingEvents.contains(precedingEventInst.getDbId().toString())) {
							updatedPrecedingEventInstances.add(precedingEventInst);
						}
					}
					// Add preceding events to inferred instance and commit them together. The copy held in the map is
					// stale after the commit, so it is replaced with a fresh one.
					if (!updatedPrecedingEventInstances.isEmpty()) {
						for (SimpleInstance precedingEventInst : updatedPrecedingEventInstances) {
							inferredEventInst = instanceUtilities.addAttributeValueIfNecessary(
								inferredEventInst, precedingEventInst, ReactomeJavaConstants.precedingEvent);
						}
						curatorToolAPI.commit(inferredEventInst);
						sourceInstanceToInferredInstance.put(inferrableEventInst.getDbId(), curatorToolAPI.refresh(inferredEventInst));
					}
				}
				seenPrecedingEvent.add(inferrableEventInst.getDbId());
			}
		}
	}

	private List<SimpleInstance> getPathways(List<SimpleInstance> events) {
		return events.stream().filter(this::isPathway).collect(Collectors.toList());
	}

	private boolean isPathway(SimpleInstance event) {
		return Arrays.asList(ReactomeJavaConstants.Pathway, ReactomeJavaConstants.CellLineagePath, "TopLevelPathway")
			.contains(event.getSchemaClassName());
	}

	public void setInferredEvent(Map<Long, SimpleInstance> inferredEventCopy) {
		sourceInstanceToInferredInstance = inferredEventCopy;
	}

	private InstanceUtilities getUtils() {
		return this.instanceUtilities;
	}

	private ConfigProperties getConfigProperties() {
		return this.configProperties;
	}
}
